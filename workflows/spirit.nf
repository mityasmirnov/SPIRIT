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

    //
    // Genotype checks (DNA-DNA, DNA-RNA, RNA-RNA, array-DNA): somalier fingerprints from every alignment / VCF.
    // A multi-sample VCF listed on several rows is extracted once.
    //
    def ch_genotype_files = ch_samplesheet
        .filter { _meta, gfile, _index -> gfile }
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
        def ch_dna_in = SOMALIER_RELATE.out.pairs_tsv.join(SOMALIER_RELATE.out.samples_tsv)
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
    // Pedigree curation: curated PED file and the review of the recorded pedigree against the genetics
    //
    if (params.somalier_sites) {
        SPIRITQC_PEDIGREE(
            SOMALIER_RELATE.out.pairs_tsv.combine(ch_sex.collect().map { s -> [ s ] }),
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
