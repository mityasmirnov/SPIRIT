# mityasmirnov/spirit

**SPIRIT** (Sample Pairing, Identity, Relatedness and Integrity Testing) checks that every data file of a study belongs to
the individual it is labelled with, and that the individuals relate to each other as recorded. It covers DNA (exome,
genome, genotyping arrays), RNA-seq and proteomics in one run, and is meant as a gate before new data enter an analysis.

![SPIRIT metro map](docs/images/metro_map.svg)

![SPIRIT overview](docs/figures/spirit_overview.png)

## What SPIRIT checks

| Check | Question | Method |
|---|---|---|
| DNA–DNA | Do files recorded for one individual share one genotype, and do files of different individuals differ? | somalier fingerprints at common SNPs: relatedness, IBS0, homozygous concordance |
| DNA–RNA, RNA–RNA | Is the RNA-seq sample from the recorded individual? | somalier on the RNA alignment (expressed common SNPs) |
| array–DNA | Does the genotyping array agree with sequencing? | somalier with the array VCF as input |
| RNA–protein | Is the proteome from the same individual as the RNA? | correlation of standardised expression; the recorded partner must stand out |
| protein–protein | Are replicate proteomes from the same individual? | the same correlation test within the protein matrix |
| Relatedness | Do the recorded families agree with the genetics? | somalier relatedness against the recorded parents and families |
| Sex | Does the molecular sex agree with the recorded sex? | DNA: X heterozygosity and Y depth; RNA: XIST and chrY genes; protein: chrY proteins |
| Ancestry | Does the genetic ancestry agree with the record? | somalier ancestry on a labelled reference panel (optional) |
| Contamination | Is a DNA sample a mixture of two individuals? | somalier contamination estimate (CHARR) |

Every expected pair gets one call: **MATCH**, **AMBIGUOUS**, **MISMATCH** or **NOT TESTABLE** (too little shared
signal). A missing modality is a coverage gap, not an error. When a pair is a MISMATCH, SPIRIT reports the best partner
in the study, so a swap is shown together with its other half. Genotype problems are also reported in six classes:

1. same individual, different genotype;
2. different individuals, same genotype;
3. recorded parent and child not first-degree;
4. first-degree relatives across families;
5. molecular sex differs from the recorded sex;
6. genetic ancestry differs from the record.

Each data file then gets a status: **fail** (a MISMATCH or a conflict), **check** (AMBIGUOUS, or contamination above the
threshold) or **pass**. Details: [docs/DESIGN.md](docs/DESIGN.md) and [docs/output.md](docs/output.md).

### How the genotype checks work

somalier extracts genotypes at a fixed set of common, well-behaved SNPs from every alignment or VCF and compares all
pairs. Relatedness is about 1 for two files of one individual, about 0.5 for parent and child or full siblings, about 0.25
for second-degree relatives and about 0 for unrelated individuals. SPIRIT calls a recorded same-individual pair MATCH at
relatedness ≥ 0.8 and MISMATCH below 0.5; a pair of different individuals at ≥ 0.8 is a mix-up; recorded parents must
fall between 0.35 and 0.8. RNA covers fewer sites than DNA; pairs with fewer than `--min_sites` shared informative sites
are NOT TESTABLE. Sex comes from the X heterozygosity relative to the autosomes and, where depth exists, the Y depth.
It is computed for DNA and array files only, because RNA shows skewed X inactivation.

### How the expression checks work

Both matrices are log-transformed where needed, standardised per gene (median and MAD) and centred per batch (the
`batch` column of the sample sheet). Every sample of one matrix is correlated with every sample of the other over the
shared genes. For a sample, the correlation with its recorded partner is turned into a robust z-score against its
correlations with all other samples. MATCH needs the best partner to be the recorded individual and z ≥ 4; MISMATCH is
z < 2. Removing principal components is available (`--expr_pcs`) but off by default, because replicate files of one
individual form strong components themselves and the removal can erase the signal a replicate check needs. Sex from
expression uses the chrY genes and XIST (RNA) or the chrY proteins (protein), split into two groups; a cohort of one
sex gives "unknown" rather than a forced split.

## Usage

Prepare a sample sheet with one row per data file:

```csv
sample,individual,family,father,mother,sex,modality,batch,file,index
DNA_A,A,F1,,,female,dna,,A.cram,A.cram.crai
RNA_A,A,F1,,,female,rna,run1,A.rna.bam,A.rna.bam.bai
PROT_A,A,F1,,,female,protein,plex1,,
```

`sample` must equal the sample name inside the alignment (read-group SM) or VCF, and the column name in the expression
matrices. Rows of a multi-sample VCF may share one `file`; it is read once. Then run:

```bash
nextflow run mityasmirnov/spirit \
   -profile <docker/singularity/apptainer/conda> \
   --input samplesheet.csv \
   --fasta genome.fa --somalier_sites sites.hg38.vcf.gz \
   --rna_matrix rna_counts.tsv --protein_matrix protein_log2.tsv \
   --outdir results
```

Every part is optional: without `--somalier_sites` the genotype checks are skipped; without a matrix its expression
checks are skipped. somalier publishes sites files for GRCh37 and GRCh38. See [docs/usage.md](docs/usage.md).

Test run on a synthetic study (no real data; 24 individuals, 76 files, 4 planted errors):

```bash
nextflow run mityasmirnov/spirit -profile test,docker --outdir results
```

## Python library

The checks run in a small Python package, `spiritqc` (`pip install .`), with one command per pipeline step:
`spiritqc expr-match`, `expr-sex`, `dna`, `verdict` and `simulate`. Tests: `pytest`.

## Credits

SPIRIT was written by Dmitrii Smirnov.

## Citations

The tools SPIRIT uses are listed in [CITATIONS.md](CITATIONS.md). The pipeline is built with the
[nf-core](https://nf-co.re) template:

> Ewels PA, Peltzer A, Fillinger S, et al. The nf-core framework for community-curated bioinformatics pipelines.
> Nat Biotechnol. 2020;38(3):276-278. doi: [10.1038/s41587-020-0439-x](https://dx.doi.org/10.1038/s41587-020-0439-x).

## License

MIT
