# mityasmirnov/spirit: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v0.2.0dev - [unreleased]

### `Added`

- Selectable relatedness tool (`--relatedness_tool`): KING-robust in plink2 (default), akt kin, plink 1.9 `--genome`,
  peddy or somalier; `spiritqc relate` reads each tool's output into one pair table, so the same IBS0 rules type the
  relationships; alignments are genotyped at the common sites with bcftools; nf-test per tool.
- Protein sex: where a matrix calls almost no recorded male male, the recorded-male / called-female check is not applied and the output says so (`notes`; `--protein_sex_min_males`, `--protein_sex_max_male_share`).
- Fixes: BCFTOOLS_MPILEUP ran once for any number of alignments; false MISMATCH on NaN z, tiny matrices and too many PCs; NaN IBS0 no longer fails a parent-child pair; duplicate sample ids and unknown modalities are refused; `dna-rna` ignores alignment rows.
- Consensus across edges: a DNA-protein MISMATCH of an individual whose DNA-RNA and RNA-protein pairs both MATCH is a check (conflict class 12), not a failure.
- DNA-RNA identity from RNA variant calls (`spiritqc dna-rna`): one-sided genotype score (share of the RNA's alt calls a DNA carries, among its genotyped sites), MATCH at 0.90, MISMATCH below 0.80 with another person at 0.90; no alignments needed. In the pipeline, RNA rows with a VCF / BCF are checked this way against the DNA genotype matrix instead of going to somalier (`--dna_rna`, default true).
- Ancestry is NOT_TESTABLE below a call rate (`--min-call-rate`, default 0.8); karyotype screen (XXY-like / X0-like patterns across files, conflict class 11, a check).
- DNA-protein identity (`spiritqc dnaprot-prepare / -cv / -fit / -score`, pipeline options `--dnaprot_prepared` and
  `--dnaprot_model`): cis gene- and peptide-level effects plus rare loss alleles, a second-level logistic model on
  person-grouped cross-validation, thresholds from different-person and same-person pairs, three-way call with a margin
  (conflict class 10); CPU only; nf-test on a synthetic study with a planted label swap.
- `--dnaprot_fit`: the DNA-protein model is fitted inside the pipeline (subworkflow `DNAPROT_FIT`: prepare, cv, fit, score) from a VCF and tables; `--dnaprot_min_proteins`; tests of the `dnaprot-*` commands and of the threshold safety rule.

## v0.1.0 - [2026-12-16]

Initial release of mityasmirnov/spirit, created with the [nf-core](https://nf-co.re/) template.

### `Added`

- Sample sheet with individual, family, parents, recorded sex, modality, batch and ancestry per data file.
- Genotype checks with somalier (extract, relate, ancestry): pair calls for DNA–DNA, DNA–RNA, RNA–RNA and array–DNA,
  relatedness against the pedigree, DNA sex, CHARR contamination, six conflict classes.
- Expression checks: RNA–protein, protein–protein and RNA–RNA matching by batch-centred correlation with a robust
  z-score; sex from RNA (chrY genes, XIST) and protein (chrY proteins).
- Verdict per data file and per pair; MultiQC tables.
- Optional VerifyBamID2 contamination estimate (FREEMIX) beside somalier's CHARR; test on public nf-core data.
- Pedigree curation (`spiritqc pedigree`): curated PED file for drawing tools and a review table of corrections
  suggested by the genetics (sex, parent sex, parent links, siblings, relatives across families, duplicates).
- Duplicates per modality: DNA and RNA by genotype (somalier), RNA and protein by expression profile (class 8).
- Protein sex analysed by default; its discrepancies are a check (class 9), not a failure.
- Documentation: every check by modality, tool and status (implemented or planned); metro map with ancestry, sex per
  modality, duplicates and pedigree curation.
- Method changes: expression matching removes min(20, samples / 40) principal
  components and each sample's median; optional `condition` column; first-degree pairs split by IBS0; excess
  heterozygosity flag (possible mixture) whose pairs give no relationship evidence; DNA sex thresholds and Y-depth rule
  fixed; sex calls by a two-component mixture with a one-sex guard; protein sex opt-in (`--protein_sex`) with
  Y-specific markers; several families per person (`|`); numeric ids accepted in the sample sheet.
- Python package `spiritqc` with its container and conda environment; synthetic test study (`-profile test`).

### `Fixed`

### `Dependencies`

- somalier 0.3.6 (nf-core modules), MultiQC, Python ≥ 3.10 with numpy, pandas, pyarrow.
- Image `ghcr.io/mityasmirnov/spiritqc:0.1.0`, digest `sha256:5d4e71f8b641317e3abdf801614187e60233ba9f949a649021d6ea2befbe19b8`.

### `Deprecated`
