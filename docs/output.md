# mityasmirnov/spirit: Output

## Introduction

This document describes the output produced by the pipeline. Most of the plots are taken from the MultiQC report, which summarises results at the end of the pipeline.

The directories listed below will be created in the results directory after the pipeline has finished. All paths are relative to the top-level results directory.

## Pipeline overview

- [Genotype checks](#genotype-checks): somalier fingerprints, relatedness, ancestry, and SPIRIT's pair calls, DNA sex and contamination
- [Expression checks](#expression-checks): RNA–protein, protein–protein and RNA–RNA matching, and sex from expression
- [Verdict](#verdict): one row per data file and one row per checked pair
- [MultiQC](#multiqc): the run report, with the verdict and pair tables
- [Pipeline information](#pipeline-information): run metrics

### Genotype checks

<details markdown="1">
<summary>Output files</summary>

- `somalier/`: `spirit.pairs.tsv` and `spirit.samples.tsv` (somalier relate: every pair and every sample), `spirit.html`
  (somalier's interactive report), `*.somalier-ancestry.tsv` / `.html` when ancestry is run.
- `spiritqc/`
  - `spirit.dna_pairs.tsv`: one row per recorded same-individual pair, recorded parent–child pair and unexpected close
    pair. Columns: `sample_a`, `sample_b`, `pair_type` (for example `DNA-RNA`), `expected` (same, parent-child,
    different, unrelated), `observed` (same, first-degree, second-degree, unrelated), `relatedness`, `ibs0`,
    `n_sites`, `call`, `conflict` (class 1–4, see below).
  - `spirit.dna_rna.pairs.tsv` (with RNA variant calls in the sheet): one row per RNA VCF / BCF and DNA file of the same individual.
    Columns: `sample_a` (DNA), `sample_b` (RNA), `pair_type` (`DNA-RNA genotype`), `expected` (same), `score` (share of the RNA's
    alternative-allele calls that the DNA carries), `n_sites` (sites of the score), `call`, `conflict` (class 1 on a MISMATCH),
    `best_other` (the best score of another individual's DNA).
  - `spirit.dna_sex.tsv`: per DNA / array file: `x_het_ratio` (X heterozygosity relative to the autosomes; about 0 in
    males, about 1 in females), `y_depth_ratio` (Y depth relative to the autosomes), `sex_predicted`, `sex_recorded`,
    `contamination` (CHARR), `conflict` (class 5).
  - `spirit.ancestry.tsv`: predicted and recorded ancestry, `call_rate` (share of the ancestry sites with a genotype) and `conflict` (class 6). A file below `--min-call-rate` (default 0.8) is `NOT_TESTABLE`: exome-only genotypes make the classifier drift to the majority population.

</details>

### Contamination (optional)

<details markdown="1">
<summary>Output files</summary>

- `verifybamid/`: `<sample>.selfSM` (FREEMIX = estimated fraction of reads from another individual), `<sample>.log`,
  `<sample>.Ancestry` (VerifyBamID2's ancestry PCs).

</details>

### Pedigree curation

<details markdown="1">
<summary>Output files</summary>

- `spiritqc/spirit.ped`: curated six-column PED file (family, individual, father, mother, sex 1 / 2 / 0, phenotype 0)
  for drawing tools; recorded links kept, molecular sex only where the record has none, unsampled parents added.
- `spiritqc/spirit.pedigree_review.tsv`: `issue`, `family`, `individual_a`, `individual_b`, `evidence` (relationship,
  relatedness, IBS0 fraction, or the sexes) and `suggestion`.

</details>

### Expression checks

<details markdown="1">
<summary>Output files</summary>

- `spiritqc/`
  - `<a>_<b>.expr_pairs.tsv` (for example `rna_protein.expr_pairs.tsv`): one row per recorded pair of files of one
    individual (`expected` = same), plus pairs of different individuals with the same profile (`expected` = different,
    `conflict` 8). `r`: correlation with the recorded partner; `z`: robust z of `r` against the sample's correlations with
    all other samples; `rank`: rank of the recorded partner; `best_partner`, `best_r`: the best-correlated sample;
    `n_features`: shared genes used; `call`.
  - `<modality>_sex.expr_sex.tsv`: `sex_score` (chrY level minus XIST level, standardised), `sex_predicted`,
    `sex_recorded`, `conflict` (class 5), and `y_high`, `xist_high` (yes / no: chrY genes and XIST called on their own, the input of the karyotype screen).

</details>

### Verdict

<details markdown="1">
<summary>Output files</summary>

- `spiritqc/spirit.samples.tsv`: one row per data file: `identity` (the worst call over its pairs; NOT_TESTABLE when it
  has none), `n_pairs`, `sex_recorded`, `sex_predicted`, `sex_by_modality` (predicted sex of every modality of the
  individual, for the cross-modality concordance), `contamination` (somalier CHARR), `freemix` (VerifyBamID2, when run), `conflicts` (in words) and `status`
  (fail, check or pass).
- `spiritqc/spirit.pairs.tsv`: all pair rows of all checks together (also `DNA-PROTEIN` rows from the DNA-protein option and `DNA-RNA genotype` rows from `spiritqc dna-rna`).
- `spiritqc/dnaprot.pairs.tsv`, `spiritqc/dnaprot.calls.tsv` (DNA-protein option): the recorded DNA-proteome pairs with score, best other proteome, informative loci and call.
- `spiritqc/dnaprot.prepared/`, `spiritqc/dnaprot.cv/`, `spiritqc/dnaprot.model/` (with `--dnaprot_fit`): the prepared input (reusable as `--dnaprot_prepared`); the cross-validated pair scores (`pair_scores.parquet`), the per-route table (`routes_summary.csv`), the held-out three-way check (`three_way_cv_heldout.csv`) and the cuts (`thresholds.json`: `T_match`, `T_mismatch`, `margin`, `safety_raised`); the fitted model (`model.json` and the route tables, reusable as `--dnaprot_model`).
- `notes` (in `spirit.samples.tsv`): why a check was not applied, for example `protein sex not calibrated in this matrix (N recorded males, X % called male): male-recorded / female-called check not applied`. A missing check is not a confirmation.
- `karyotype_pattern` (in `spirit.samples.tsv`): `XXY-like` or `X0-like` with a confidence (high: the Y evidence comes from a DNA file or two or more files; low: a single RNA file, which can also be a mixed sample), empty otherwise. The screen needs votes from at least two files of the individual.
- `spiritqc/*_mqc.tsv`: the same two tables for MultiQC.

</details>

Conflict classes: 1 same individual, different genotype; 2 different individuals, same genotype; 3 recorded parent and
child not first-degree; 4 first-degree relatives across families; 5 molecular sex differs from the recorded sex;
6 genetic ancestry differs from the record; 7 molecular sex differs between DNA and RNA of one individual;
8 possible duplicate expression profile (check); 9 protein sex differs (low reliability; status check);
10 DNA and proteome do not match (DNA-protein option); 11 sex-chromosome pattern, possible XXY or X0 (check); 12 DNA-protein mismatch that contradicts matching DNA-RNA and RNA-protein pairs (check).

### MultiQC

<details markdown="1">
<summary>Output files</summary>

- `multiqc/`
  - `multiqc_report.html`: a standalone HTML file that can be viewed in your web browser.
  - `multiqc_data/`: directory containing parsed statistics from the different tools used in the pipeline.
  - `multiqc_plots/`: directory containing static images from the report in various formats.

</details>

[MultiQC](http://multiqc.info) is a visualization tool that generates a single HTML report summarising all samples in your project. Most of the pipeline QC results are visualised in the report and further statistics are available in the report data directory.

Results generated by MultiQC collate pipeline QC from supported tools e.g. FastQC. The pipeline has special steps which also allow the software versions to be reported in the MultiQC output for future traceability. For more information about how to use MultiQC reports, see <http://multiqc.info>.

### Pipeline information

<details markdown="1">
<summary>Output files</summary>

- `pipeline_info/`
  - Reports generated by Nextflow: `execution_report.html`, `execution_timeline.html`, `execution_trace.txt` and `pipeline_dag.dot`/`pipeline_dag.svg`.
  - Reformatted samplesheet files used as input to the pipeline: `samplesheet.valid.csv`.
  - Parameters used by the pipeline run: `params.json`.

</details>

[Nextflow](https://docs.seqera.io/platform-cloud/reports/overview) provides excellent functionality for generating various reports relevant to the running and execution of the pipeline. This will allow you to troubleshoot errors with the running of the pipeline, and also provide you with other information such as launch commands, run times and resource usage.
