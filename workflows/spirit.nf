/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { MULTIQC                } from '../modules/nf-core/multiqc/main'
include { SOMALIER_EXTRACT       } from '../modules/nf-core/somalier/extract/main'
include { SOMALIER_RELATE        } from '../modules/nf-core/somalier/relate/main'
include { SOMALIER_ANCESTRY      } from '../modules/nf-core/somalier/ancestry/main'
include { VERIFYBAMID_VERIFYBAMID2 } from '../modules/nf-core/verifybamid/verifybamid2/main'
include { SPIRITQC_EXPR_MATCH    } from '../modules/local/spiritqc/expr_match/main'
include { SPIRITQC_EXPR_SEX      } from '../modules/local/spiritqc/expr_sex/main'
include { SPIRITQC_DNA           } from '../modules/local/spiritqc/dna/main'
include { SPIRITQC_VERDICT       } from '../modules/local/spiritqc/verdict/main'
include { SPIRITQC_PEDIGREE      } from '../modules/local/spiritqc/pedigree/main'
include { SPIRITQC_RELATE        } from '../modules/local/spiritqc/relate/main'
include { SPIRITQC_DNAPROT       } from '../modules/local/spiritqc/dnaprot/main'
include { SPIRITQC_DNA_RNA       } from '../modules/local/spiritqc/dnarna/main'
include { DNAPROT_FIT            } from '../subworkflows/local/dnaprot_fit/main'
include { BCFTOOLS_VIEW as BCFTOOLS_VIEW_SITES     } from '../modules/nf-core/bcftools/view/main'
include { BCFTOOLS_VIEW as BCFTOOLS_VIEW_AUTOSOMES } from '../modules/nf-core/bcftools/view/main'
include { BCFTOOLS_VIEW as BCFTOOLS_VIEW_RNA       } from '../modules/nf-core/bcftools/view/main'
include { BCFTOOLS_MPILEUP       } from '../modules/nf-core/bcftools/mpileup/main'
include { BCFTOOLS_MERGE         } from '../modules/nf-core/bcftools/merge/main'
include { PLINK2_KING            } from '../modules/local/plink2/king/main'
include { AKT_KIN                } from '../modules/local/akt/kin/main'
include { PLINK_VCF              } from '../modules/nf-core/plink/vcf/main'
include { PLINK_GENOME           } from '../modules/nf-core/plink/genome/main'
include { PEDDY                  } from '../modules/nf-core/peddy/main'
include { paramsSummaryMap       } from 'plugin/nf-schema'
include { paramsSummaryMultiqc   } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText } from '../subworkflows/local/utils_nfcore_spirit_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow SPIRIT {

    take:
    ch_samplesheet // channel: samplesheet read in from --input
    multiqc_config
    multiqc_logo
    multiqc_methods_description
    outdir

    main:

    def ch_versions = channel.empty()
    def ch_multiqc_files = channel.empty()
    def ch_sheet = channel.value(file(params.input, checkIfExists: true))
    def ch_pairs = channel.empty()
    def ch_sex = channel.empty()
    def ch_ancestry = channel.value([])
    def ch_rel_pairs = channel.empty()

    //
    // Genotype checks (DNA-DNA, DNA-RNA, RNA-RNA, array-DNA): somalier fingerprints from every alignment / VCF.
    // A multi-sample VCF listed on several rows is extracted once.
    //
    // RNA variant calls (VCF / BCF) list only the sites with an alternative allele, so they are no somalier input: with a DNA
    // genotype matrix (any relatedness tool but somalier) they are compared with the DNA by `spiritqc dna-rna` instead.
    def rna_calls = params.dna_rna && params.somalier_sites && params.relatedness_tool != 'somalier'
    def ch_genotype_files = ch_samplesheet
        .filter { _meta, gfile, _index -> gfile }
        .filter { meta, gfile, _index -> !rna_calls || meta.modality != 'rna' || gfile.name ==~ /.*\.(bam|cram)$/ }
        .map { _meta, gfile, index -> [ gfile, index ] }
        .unique()
        .map { gfile, index -> [ [ id: gfile.name.replaceAll(/\.(bam|cram|vcf\.gz|bcf)$/, '') ], gfile, index ] }

    if (params.somalier_sites) {
        def fasta = channel.value([ [ id: 'fasta' ], file(params.fasta, checkIfExists: true) ])
        def fai   = channel.value([ [ id: 'fai' ], file(params.fasta_fai ?: "${params.fasta}.fai", checkIfExists: true) ])
        def sites = channel.value([ [ id: 'sites' ], file(params.somalier_sites, checkIfExists: true) ])
        SOMALIER_EXTRACT(ch_genotype_files, fasta, fai, sites)
        def ch_extracts = SOMALIER_EXTRACT.out.extract.map { _meta, f -> f }.flatten().collect()
        SOMALIER_RELATE(ch_extracts.map { f -> [ [ id: 'spirit' ], f, [] ] }, [], [ [:], [] ])
        if (params.somalier_ancestry_labels && params.somalier_ancestry_dir) {
            def labelled = channel.value([ [ id: 'reference' ], file(params.somalier_ancestry_labels, checkIfExists: true),
                                           files("${params.somalier_ancestry_dir}/*.somalier", checkIfExists: true) ])
            SOMALIER_ANCESTRY(ch_extracts.map { f -> [ [ id: 'spirit' ], f ] }, labelled)
            ch_ancestry = SOMALIER_ANCESTRY.out.tsv.map { _meta, f -> f }
        }
        //
        // Relationships between DNA / array files with the selected tool (default KING-robust in plink2); somalier keeps
        // the pairs that involve RNA. All tools write one pair table (spiritqc relate), so the SPIRIT rules apply.
        //
        ch_rel_pairs = SOMALIER_RELATE.out.pairs_tsv
        if (params.relatedness_tool != 'somalier') {
            def ch_dna_geno = ch_samplesheet
                .filter { meta, gfile, _index -> meta.modality in ['dna', 'array'] && gfile }
                .map { _meta, gfile, index -> [ gfile, index ] }
                .unique()
                .map { gfile, index -> [ [ id: gfile.name.replaceAll(/\.(bam|cram|vcf\.gz|bcf)$/, '') ], gfile, index ] }
                .branch { _meta, gfile, _index ->
                    vcf: gfile.name ==~ /.*\.(vcf\.gz|bcf)$/
                    aln: true
                }
            def sites_file = file(params.somalier_sites, checkIfExists: true)
            // VCFs: the common SNPs only; alignments: genotypes called at the same sites
            BCFTOOLS_VIEW_SITES(ch_dna_geno.vcf, [], sites_file, [])
            BCFTOOLS_MPILEUP(ch_dna_geno.aln.map { meta, aln, _index -> [ meta, aln, sites_file, sites_file ] },
                             fasta.combine(fai).map { m, f, _m2, i -> [ m, f, i ] }.first(), false)
            def ch_geno = BCFTOOLS_VIEW_SITES.out.vcf.join(BCFTOOLS_VIEW_SITES.out.index)
                .mix(BCFTOOLS_MPILEUP.out.vcf.join(BCFTOOLS_MPILEUP.out.index))
            def ch_geno_list = ch_geno.map { _meta, v, i -> [ v, i ] }.collect(flat: false)
            // one file is the matrix already; several are merged
            def ch_matrix = ch_geno_list.branch { l -> one: l.size() == 1; many: true }
            BCFTOOLS_MERGE(ch_matrix.many.map { l -> [ [ id: 'matrix' ], l.collect { p -> p[0] }, l.collect { p -> p[1] }, [] ] },
                           [ [:], [], [] ])
            def ch_mat = ch_matrix.one.map { l -> [ [ id: 'matrix' ], l[0][0], l[0][1] ] }
                .mix(BCFTOOLS_MERGE.out.vcf.join(BCFTOOLS_MERGE.out.index))
            //
            // DNA-RNA identity from RNA variant calls: every RNA VCF / BCF of the sheet against the DNA genotype matrix
            //
            if (rna_calls) {
                def ch_rna_calls = ch_samplesheet
                    .filter { meta, gfile, _index -> meta.modality == 'rna' && gfile && gfile.name ==~ /.*\.(vcf\.gz|bcf)$/ }
                    .map { _meta, gfile, index -> [ gfile, index ] }
                    .unique()
                    .map { gfile, index -> [ [ id: gfile.name.replaceAll(/\.(vcf\.gz|bcf)$/, '') ], gfile, index ] }
                    .branch { _meta, gfile, _index ->
                        bcf: gfile.name.endsWith('.bcf')
                        vcf: true
                    }
                BCFTOOLS_VIEW_RNA(ch_rna_calls.bcf, [], [], [])  // spiritqc reads VCF text: <name>.bcf becomes <name>.vcf.gz
                def ch_rna_vcfs = ch_rna_calls.vcf.map { _meta, gfile, _index -> gfile }
                    .mix(BCFTOOLS_VIEW_RNA.out.vcf.map { _meta, f -> f })
                    .collect()
                SPIRITQC_DNA_RNA(ch_mat.map { _meta, v, _i -> [ [ id: 'spirit' ], v ] }.combine(ch_rna_vcfs.map { l -> [ l ] }), ch_sheet)
                ch_pairs = ch_pairs.mix(SPIRITQC_DNA_RNA.out.pairs.map { _meta, f -> f })
            }
            BCFTOOLS_VIEW_AUTOSOMES(ch_mat, [], [], [])
            def ch_auto = BCFTOOLS_VIEW_AUTOSOMES.out.vcf.join(BCFTOOLS_VIEW_AUTOSOMES.out.index)
            def ch_result = channel.empty()
            if (params.relatedness_tool == 'plink2_king') {
                PLINK2_KING(ch_auto)
                ch_result = PLINK2_KING.out.kin0
            } else if (params.relatedness_tool == 'akt') {
                AKT_KIN(ch_auto)
                ch_result = AKT_KIN.out.kin
            } else if (params.relatedness_tool == 'plink_genome') {
                PLINK_VCF(ch_auto.map { meta, v, _i -> [ meta, v ] })
                PLINK_GENOME(PLINK_VCF.out.bed.join(PLINK_VCF.out.bim).join(PLINK_VCF.out.fam))
                ch_result = PLINK_GENOME.out.genome
            } else if (params.relatedness_tool == 'peddy') {
                // every DNA sample as a founder of its own family: peddy is used for relatedness only
                def ch_ped = ch_samplesheet
                    .filter { meta, _f, _i -> meta.modality in ['dna', 'array'] }
                    .map { meta, _f, _i -> "${meta.id}\t${meta.id}\t0\t0\t0\t-9" }
                    .collectFile(name: 'founders.ped', newLine: true)
                // peddy takes its sites as chrom:pos lines: the SPIRIT sites, autosomes only
                def ch_peddy_sites = channel.value(sites_file)
                    .map { f -> f.name.endsWith('.gz') ? f : f }
                    .collectFile(name: 'peddy_sites.txt', newLine: true) { f ->
                        def out = []
                        def reader = f.name.endsWith('.gz') ? new java.util.zip.GZIPInputStream(f.newInputStream()).newReader() : f.newReader()
                        reader.eachLine { l -> if (!l.startsWith('#')) { def c = l.split('\t'); if (!(c[0] in ['chrX', 'chrY', 'X', 'Y'])) out << "${c[0]}:${c[1]}" } }
                        out.join('\n')
                    }
                PEDDY(ch_mat, ch_ped.map { p -> [ [ id: 'ped' ], p ] }, ch_peddy_sites.map { s -> [ [ id: 'sites' ], s ] })
                ch_result = PEDDY.out.ped_check_csv
            }
            SPIRITQC_RELATE(ch_result.map { _meta, f -> [ [ id: 'spirit' ], f ] }
                                .combine(SOMALIER_RELATE.out.pairs_tsv.map { _meta, f -> f }),
                            params.relatedness_tool, ch_sheet)
            ch_rel_pairs = SPIRITQC_RELATE.out.pairs
        }
        def ch_dna_in = ch_rel_pairs.join(SOMALIER_RELATE.out.samples_tsv)
        ch_dna_in = params.somalier_ancestry_labels && params.somalier_ancestry_dir
            ? ch_dna_in.combine(ch_ancestry)
            : ch_dna_in.map { meta, pairs, samples -> [ meta, pairs, samples, [] ] }
        SPIRITQC_DNA(ch_dna_in, ch_sheet)
        ch_pairs = ch_pairs.mix(SPIRITQC_DNA.out.pairs.map { _meta, f -> f })
        ch_sex = ch_sex.mix(SPIRITQC_DNA.out.sex.map { _meta, f -> f })
        ch_ancestry = SPIRITQC_DNA.out.ancestry.map { _meta, f -> f }.ifEmpty([])
    }

    //
    // Contamination with VerifyBamID2 (optional): DNA alignments only, against a population SVD reference
    //
    def ch_freemix = channel.value([])
    if (params.verifybamid_svd_prefix) {
        def p = params.verifybamid_svd_prefix
        def svd = channel.value([ file("${p}.UD", checkIfExists: true), file("${p}.mu", checkIfExists: true), file("${p}.bed", checkIfExists: true) ])
        def ch_dna_aln = ch_samplesheet.filter { meta, gfile, _index -> meta.modality == 'dna' && gfile && gfile.name ==~ /.*\.(bam|cram)$/ }
        VERIFYBAMID_VERIFYBAMID2(ch_dna_aln, svd, [], params.fasta ? file(params.fasta, checkIfExists: true) : [])
        ch_freemix = VERIFYBAMID_VERIFYBAMID2.out.self_sm.map { _meta, f -> f }.collect().ifEmpty([])
    }

    //
    // Expression checks (RNA-protein, protein-protein, RNA-RNA) and expression sex.
    //
    def matrices = [:]
    if (params.rna_matrix)     { matrices.rna     = [ file(params.rna_matrix, checkIfExists: true), params.rna_counts ] }
    if (params.protein_matrix) { matrices.protein = [ file(params.protein_matrix, checkIfExists: true), params.protein_raw ] }
    def comparisons = []
    if (matrices.rna && matrices.protein) { comparisons << [ 'rna', 'protein' ] }
    matrices.keySet().each { m -> comparisons << [ m, m ] }
    def ch_match_in = channel.fromList(comparisons.collect { a, b ->
        [ [ id: "${a}_${b}", modality_a: a, modality_b: b, log_a: matrices[a][1], log_b: matrices[b][1] ],
          matrices[a][0], matrices[b][0] ]
    })
    SPIRITQC_EXPR_MATCH(ch_match_in, ch_sheet)
    // protein sex: analysed by default, low reliability (a discrepancy is a check, not a failure)
    def ch_sex_in = channel.fromList(matrices.findAll { m, v -> m != 'protein' || params.protein_sex }
        .collect { m, v -> [ [ id: "${m}_sex", modality: m, log: v[1] ], v[0] ] })
    SPIRITQC_EXPR_SEX(ch_sex_in, ch_sheet)
    ch_pairs = ch_pairs.mix(SPIRITQC_EXPR_MATCH.out.pairs.map { _meta, f -> f })
    ch_sex = ch_sex.mix(SPIRITQC_EXPR_SEX.out.sex.map { _meta, f -> f })

    //
    // DNA-protein identity (optional): genotype against protein effects, with a model fitted by `spiritqc dnaprot-fit`
    // (--dnaprot_prepared and --dnaprot_model) or fitted in this run from a VCF and tables (--dnaprot_fit)
    //
    if (params.dnaprot_fit) {
        def fit_inputs = [ dnaprot_vcf: params.dnaprot_vcf, dnaprot_site_gene: params.dnaprot_site_gene, dnaprot_gene_z: params.dnaprot_gene_z,
                           dnaprot_persons: params.dnaprot_persons, dnaprot_proteomes: params.dnaprot_proteomes ]
        def fit_missing = fit_inputs.findAll { _name, value -> !value }.collect { name, _value -> "--${name}" }
        if (fit_missing) {
            error("--dnaprot_fit needs ${fit_missing.join(', ')}")
        }
        DNAPROT_FIT(channel.of([
            [ id: 'dnaprot' ],
            file(params.dnaprot_vcf, checkIfExists: true),
            file(params.dnaprot_site_gene, checkIfExists: true),
            file(params.dnaprot_gene_z, checkIfExists: true),
            params.dnaprot_peptide_z ? file(params.dnaprot_peptide_z, checkIfExists: true) : [],
            params.dnaprot_lof ? file(params.dnaprot_lof, checkIfExists: true) : [],
            file(params.dnaprot_persons, checkIfExists: true),
            file(params.dnaprot_proteomes, checkIfExists: true),
        ]))
    }
    if (params.dnaprot_fit || (params.dnaprot_prepared && params.dnaprot_model)) {
        SPIRITQC_DNAPROT(
            params.dnaprot_fit
                ? DNAPROT_FIT.out.prepared_model
                : channel.value([ [ id: 'dnaprot' ], file(params.dnaprot_prepared, checkIfExists: true), file(params.dnaprot_model, checkIfExists: true) ]),
            ch_sheet
        )
        ch_pairs = ch_pairs.mix(SPIRITQC_DNAPROT.out.pairs.map { _meta, f -> f })
    }

    //
    // Pedigree curation: curated PED file and the review of the recorded pedigree against the genetics
    //
    if (params.somalier_sites) {
        SPIRITQC_PEDIGREE(
            ch_rel_pairs.combine(ch_sex.collect().map { s -> [ s ] }),
            ch_sheet
        )
        ch_multiqc_files = ch_multiqc_files.mix(SPIRITQC_PEDIGREE.out.mqc.map { _meta, f -> f })
    }

    //
    // Verdict: every check per data file, and MultiQC tables
    //
    SPIRITQC_VERDICT(
        ch_pairs.collect().ifEmpty([]).map { p -> [ [ id: 'spirit' ], p ] }
            .combine(ch_sex.collect().ifEmpty([]).map { s -> [ s ] })
            .combine(ch_ancestry.ifEmpty([]).map { a -> [ a ] })
            .combine(ch_freemix.map { f -> [ f ] }),
        ch_sheet
    )
    ch_multiqc_files = ch_multiqc_files.mix(SPIRITQC_VERDICT.out.mqc.map { _meta, f -> f })

    //
    // Collate and save software versions
    //
    def topic_versions = channel.topic("versions")
        .distinct()
        .branch { entry ->
            versions_file: entry instanceof Path
            versions_tuple: true
        }

    def topic_versions_string = topic_versions.versions_tuple
        .map { process, tool, version ->
            [ process[process.lastIndexOf(':')+1..-1], "  ${tool}: ${version}" ]
        }
        .groupTuple(by:0)
        .map { process, tool_versions ->
            tool_versions.unique().sort()
            "${process}:\n${tool_versions.join('\n')}"
        }

    def ch_collated_versions = softwareVersionsToYAML(ch_versions.mix(topic_versions.versions_file))
        .mix(topic_versions_string)
        .collectFile(
            storeDir: "${outdir}/pipeline_info",
            name:  'spirit_software_'  + 'mqc_'  + 'versions.yml',
            sort: true,
            newLine: true
        )

    //
    // MODULE: MultiQC
    //
    ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)
    def ch_summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def ch_workflow_summary = channel.value(paramsSummaryMultiqc(ch_summary_params))
    ch_multiqc_files = ch_multiqc_files.mix(ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
    def ch_multiqc_custom_methods_description = multiqc_methods_description
        ? file(multiqc_methods_description, checkIfExists: true)
        : file("${projectDir}/assets/methods_description_template.yml", checkIfExists: true)
    def ch_methods_description = channel.value(methodsDescriptionText(ch_multiqc_custom_methods_description))
    ch_multiqc_files = ch_multiqc_files.mix(ch_methods_description.collectFile(name: 'methods_description_mqc.yaml', sort: true))
    MULTIQC(
        ch_multiqc_files.flatten().collect().map { files ->
            [
                [id: 'spirit'],
                files,
                multiqc_config
                    ? file(multiqc_config, checkIfExists: true)
                    : file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true),
                multiqc_logo ? file(multiqc_logo, checkIfExists: true) : [],
                [],
                [],
            ]
        }
    )
    emit:multiqc_report = MULTIQC.out.report.map { _meta, report -> [report] }.toList() // channel: /path/to/multiqc_report.html
    versions       = ch_versions                 // channel: [ path(versions.yml) ]
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
