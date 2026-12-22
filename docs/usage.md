# mityasmirnov/spirit: Usage

> _Documentation of pipeline parameters is generated automatically from the pipeline schema and can no longer be found in markdown files._

## Introduction

SPIRIT needs a sample sheet and, for each kind of check, its data: alignments or VCFs with a reference FASTA and a
somalier sites file for the genotype checks; an RNA and / or a protein matrix for the expression checks. Every part is
optional.

## Samplesheet input

A comma-separated file with a header row and one row per data file:

```bash
--input '[path to samplesheet file]'
```

```csv title="samplesheet.csv"
sample,individual,family,father,mother,sex,modality,batch,ancestry,file,index
DNA_A,A,F1,,,female,dna,,EUR,A.cram,A.cram.crai
DNA_B,B,F1,,,male,dna,,EUR,B.cram,B.cram.crai
DNA_C,C,F1,B,A,female,dna,,EUR,C.cram,C.cram.crai
RNA_C,C,F1,B,A,female,rna,run1,,C.rna.bam,C.rna.bam.bai
PROT_C,C,F1,B,A,female,protein,plex1,,,
PROT_C_rep,C,F1,B,A,female,protein,plex2,,,
ARR_C,C,F1,B,A,female,array,,,arrays.vcf.gz,arrays.vcf.gz.csi
```

| Column | Required | Description |
| --- | --- | --- |
| `sample` | yes | Unique id of the data file. Must equal the sample name inside the alignment (read-group SM) or VCF, and the column name in the expression matrices. |
| `individual` | yes | The individual the file is recorded for. Files with the same individual are expected to match. |
| `family` | no | Family id; several ids separated by `|` for a person in more than one family. First-degree relatives with no family in common are reported. |
| `father`, `mother` | no | The `individual` of the recorded parents. Parent–child pairs must be first-degree. |
| `sex` | no | Recorded sex: `male`, `female`, `unknown` or empty. |
| `modality` | yes | `dna`, `rna`, `protein` or `array`. |
| `batch` | no | Batch of the expression data (plex, run). Expression is centred per batch before matching. |
| `condition` | no | Tissue or treatment of the sample (for example `fibroblast_untreated`). Expression is compared only between files of the same condition, because one person's expression differs legitimately between conditions: standardising, batch centring, principal components, the background of z and the duplicate scan all run within one condition (files with an empty condition form their own group). A file needs at least three possible partners in its condition to get a call (NOT_TESTABLE otherwise); an individual with files in two modalities but no condition in common is listed as NOT_TESTABLE. |
| `ancestry` | no | Recorded ancestry, in the labels of the ancestry reference panel (for example the 1000 Genomes super-populations). |
| `file`, `index` | no | BAM / CRAM / VCF.GZ / BCF and its index, for the genotype checks. Rows of one multi-sample VCF share the file; it is read once. A VCF.GZ / BCF on an RNA row holds RNA variant calls (see below). |

## Expression matrices

`--rna_matrix` and `--protein_matrix`: genes in rows (gene symbols in the first column), one column per `sample` of the
sheet; TSV, CSV or parquet. RNA is expected as raw counts (`--rna_counts false` for log values), protein as log2
intensities (`--protein_raw true` for raw intensities). Use gene symbols so that the sex markers (chrY genes, XIST) are
found.

## Genotype references

`--fasta` (with its `.fai`) is the reference of the alignments. `--somalier_sites` is a somalier sites VCF for the same
build (somalier publishes sites for GRCh37 and GRCh38). For ancestry, give the labels and the reference panel's
`.somalier` files (`--somalier_ancestry_labels`, `--somalier_ancestry_dir`), as distributed with somalier.

## Relatedness tool

`--relatedness_tool` selects the tool for relationships between DNA and array files: `plink2_king` (default; KING-robust,
fast, robust to population structure), `akt` (KING-robust), `plink_genome` (plink 1.9 `--genome`), `peddy` or `somalier`.
It needs `--somalier_sites` (the common SNPs, used for every tool). Alignments are genotyped at these sites and merged
with the VCFs into one matrix. A very small site set can make peddy's own checks fail; use the others for tiny inputs.

## DNA-RNA identity from RNA variant calls

An RNA row whose `file` is a variant-call VCF.GZ / BCF (not an alignment) is compared with the DNA by `spiritqc dna-rna`. Each RNA is scored against every DNA sample of the genotype matrix that the relatedness step builds, so the check needs `--somalier_sites`, a DNA or array file with genotypes and a `--relatedness_tool` other than `somalier`. The score is the share of the RNA's alternative-allele calls that the DNA carries, among the sites where the DNA has a genotype. MATCH at 0.90 or more, MISMATCH below 0.80 when another
person's DNA reaches 0.90, NOT_TESTABLE with fewer than 100 RNA calls or 500 genotyped sites. The DNA genotypes must include reference calls (a joint-called VCF, a genotyped gVCF or alignments): a DNA sample from a variant-only VCF has no genotype where it carries no alternative allele, would score 1.0 on every RNA, and is reported NOT_TESTABLE (less than 5 % homozygous-reference genotypes). The rows (`DNA-RNA genotype`) are written to `spiritqc/spirit.dna_rna.pairs.tsv` and enter the verdict.

These files are not given to somalier: variant calls list only the sites with an alternative allele, and somalier expects a genotype at every site. RNA alignments keep the somalier route. On this route RNA variant-call files get no RNA-RNA genotype pairs (replicates, the same RNA under two individuals) and no genotype sex. The rows of a multi-sample RNA VCF share the file, and each row reads the sample named like its `sample`; a single-sample VCF is read whatever its sample name. File names must differ between RNA files; a BCF is converted with bcftools first. An RNA whose individual has no DNA in the matrix gets no row (the log names these rows). `--dna_rna false` sends the files to somalier as before: set it for a study without DNA or array genotype files, where no matrix exists and the RNA variant calls would get no genotype check at all.

By hand: `spiritqc dna-rna --samplesheet samplesheet.csv --dna-vcf dna_matrix.vcf.gz --out dna_rna.pairs.tsv` reads the RNA VCFs at the paths of the sheet's `file` column, against a multi-sample VCF of the DNA at the common sites (its sample names must be the sheet's sample ids). With `--rna-dir DIR`, each RNA row takes the file of the same name in `DIR` instead (for a sheet that lists URLs or paths of another machine). Pass the table to `spiritqc verdict --pairs`.

## DNA-protein identity

Genotypes predict protein levels at a few thousand loci (cis effects) and rare loss alleles lower their own protein, so a
DNA file can be tested against every proteome. The model is fitted on **your own** matched DNA-proteome pairs and is
not shipped. Five steps with `spiritqc` (CPU only):

1. `dnaprot-prepare --vcf ... --gene-z ... --site-gene ... --persons ... --proteomes ... --out prepared/` writes
   the genotype matrix (int8), protein (and optional peptide) z-scores, rare loss alleles and the person table.
2. `dnaprot-cv --prepared prepared/ --out cv/` cross-validates (5 folds grouped by DNA person, three seeds), writes
   the per-route table, the held-out three-way check and the thresholds (`T_match` = 99.9th percentile of
   different-person scores, `T_mismatch` = 1st percentile of same-person scores, margin 2 to the best other proteome;
   raised to the 99.99th percentile if a held-out wrong label is called MATCH in more than 0.5 %).
3. `dnaprot-fit --prepared prepared/ --cv cv/pair_scores.parquet --thresholds cv/thresholds.json --out model/`.
4. `dnaprot-score --prepared prepared/ --model model/ --samplesheet samplesheet.csv --out scores.parquet` calls every
   recorded pair (the dna and protein rows of one individual): MATCH, MISMATCH, AMBIGUOUS, or NOT_TESTABLE (fewer than
   50 informative loci or a proteome that failed QC). `spiritqc simulate --dnaprot` writes a small synthetic study.
5. In the pipeline: `--dnaprot_prepared prepared/ --dnaprot_model model/`. A MISMATCH is conflict class 10 (status
   `fail` for both files); AMBIGUOUS is not a check, because a DNA-protein score confirms only part of
   the correct pairs.

`--dnaprot_fit` runs the same steps inside the pipeline (subworkflow `DNAPROT_FIT`: prepare, cv, fit with the held-out
thresholds, then the scoring step), so one command goes from the raw tables to the verdict:

```bash
nextflow run mityasmirnov/spirit -profile docker --input samplesheet.csv --outdir results \
    --dnaprot_fit --dnaprot_vcf dna.vcf.gz --dnaprot_site_gene site_gene.tsv --dnaprot_gene_z gene_z.tsv \
    --dnaprot_persons persons.tsv --dnaprot_proteomes proteomes.tsv
```

| Option                   | Content                                                                                              |
| ------------------------ | ---------------------------------------------------------------------------------------------------- |
| `--dnaprot_vcf`          | multi-sample VCF (plain or gzipped) of the DNA samples; sample names = the sheet's sample ids        |
| `--dnaprot_site_gene`    | TSV `chrom`, `pos`, `gene`: the biallelic sites to use and the gene each lies in                     |
| `--dnaprot_gene_z`       | genes x proteomes matrix of protein z-scores; column names = the sheet's sample ids of the proteomes |
| `--dnaprot_persons`      | TSV `dna`, `proteome`, `plex`: persons whose DNA and proteome are known to belong together           |
| `--dnaprot_proteomes`    | TSV `proteome`, `plex`, `proteins_quantified`, `qc_pass` for every proteome to score                 |
| `--dnaprot_peptide_z`    | optional TSV `proteome`, `gene`, `peptide`, `z` (peptide-level route)                                |
| `--dnaprot_lof`          | optional TSV `dna`, `gene`, `hom`: rare loss alleles                                                 |
| `--dnaprot_min_proteins` | optional: proteomes with fewer quantified proteins are NOT_TESTABLE (also with `--dnaprot_prepared`) |

The model learns only from the pairs in `--dnaprot_persons`: list pairs you have confirmed, because a wrong pair in this
table lowers `T_mismatch` and hides real mismatches. Every DNA sample of the VCF is scored against every proteome of
`--dnaprot_proteomes`, whether or not it is among those persons. The prepared directory, the cross-validation tables
with `thresholds.json` and the model are published (see [output](output.md)); give them as `--dnaprot_prepared` and
`--dnaprot_model` to repeat the scoring without a new fit. With `--dnaprot_fit`, `--dnaprot_prepared` and
`--dnaprot_model` are ignored.

## Contamination

somalier always reports a contamination estimate (CHARR) for DNA files. For VerifyBamID2 as well, give
`--verifybamid_svd_prefix`: the prefix of an SVD reference (`<prefix>.UD`, `.mu`, `.bed`) for the build of the
alignments, such as the 1000 Genomes resources distributed with VerifyBamID2. It runs on every DNA BAM / CRAM. A file
with an estimate above `--max_contamination` (default 0.03) gets status `check`.

## Running the pipeline

The typical command for running the pipeline is as follows:

```bash
nextflow run mityasmirnov/spirit --input ./samplesheet.csv --outdir ./results  -profile docker
```

This will launch the pipeline with the `docker` configuration profile. See below for more information about profiles.

Note that the pipeline will create the following files in your working directory:

```bash
work                # Directory containing the nextflow working files
<OUTDIR>            # Finished results in specified location (defined with --outdir)
.nextflow_log       # Log file from Nextflow
# Other nextflow hidden files, eg. history of pipeline runs and old logs.
```

If you wish to repeatedly use the same parameters for multiple runs, rather than specifying each flag in the command, you can specify these in a params file.

Pipeline settings can be provided in a `yaml` or `json` file via `-params-file <file>`.

> [!WARNING]
> Do not use `-c <file>` to specify parameters as this will result in errors. Custom config files specified with `-c` must only be used for [tuning process resource specifications](https://nf-co.re/docs/running/run-pipelines#configuring-pipelines), other infrastructural tweaks (such as output directories), or module arguments (args).

The above pipeline run specified with a params file in yaml format:

```bash
nextflow run mityasmirnov/spirit -profile docker -params-file params.yaml
```

with:

```yaml title="params.yaml"
input: './samplesheet.csv'
outdir: './results/'
<...>
```

You can also generate such `YAML`/`JSON` files via [nf-core/launch](https://nf-co.re/launch).

### Updating the pipeline

When you run the above command, Nextflow automatically pulls the pipeline code from GitHub and stores it as a cached version. When running the pipeline after this, it will always use the cached version if available - even if the pipeline has been updated since. To make sure that you're running the latest version of the pipeline, make sure that you regularly update the cached version of the pipeline:

```bash
nextflow pull mityasmirnov/spirit
```

### Reproducibility

It is a good idea to specify the pipeline version when running the pipeline on your data. This ensures that a specific version of the pipeline code and software are used when you run your pipeline. If you keep using the same tag, you'll be running the same version of the pipeline, even if there have been changes to the code since.

First, go to the [mityasmirnov/spirit releases page](https://github.com/mityasmirnov/spirit/releases) and find the latest pipeline version - numeric only (eg. `1.3.1`). Then specify this when running the pipeline with `-r` (one hyphen) - eg. `-r 1.3.1`. Of course, you can switch to another version by changing the number after the `-r` flag.

This version number will be logged in reports when you run the pipeline, so that you'll know what you used when you look back in the future. For example, at the bottom of the MultiQC reports.

To further assist in reproducibility, you can use share and reuse [parameter files](#running-the-pipeline) to repeat pipeline runs with the same settings without having to write out a command with every single parameter.

> [!TIP]
> If you wish to share such profile (such as upload as supplementary material for academic publications), make sure to NOT include cluster specific paths to files, nor institutional specific profiles.

## Core Nextflow arguments

> [!NOTE]
> These options are part of Nextflow and use a _single_ hyphen (pipeline parameters use a double-hyphen)

### `-profile`

Use this parameter to choose a configuration profile. Profiles can give configuration presets for different compute environments.

Several generic profiles are bundled with the pipeline which instruct the pipeline to use software packaged using different methods (Docker, Singularity, Podman, Shifter, Charliecloud, Apptainer, Conda) - see below.

> [!IMPORTANT]
> We highly recommend the use of Docker or Singularity containers for full pipeline reproducibility, however when this is not possible, Conda is also supported.

Note that multiple profiles can be loaded, for example: `-profile test,docker` - the order of arguments is important!
They are loaded in sequence, so later profiles can overwrite earlier profiles.

If `-profile` is not specified, the pipeline will run locally and expect all software to be installed and available on the `PATH`. This is _not_ recommended, since it can lead to different results on different machines dependent on the computer environment.

- `test`
  - A profile with a complete configuration for automated testing
  - Includes links to test data so needs no other parameters
- `docker`
  - A generic configuration profile to be used with [Docker](https://docker.com/)
- `singularity`
  - A generic configuration profile to be used with [Singularity](https://sylabs.io/docs/)
- `podman`
  - A generic configuration profile to be used with [Podman](https://podman.io/)
- `shifter`
  - A generic configuration profile to be used with [Shifter](https://nersc.gitlab.io/development/shifter/how-to-use/)
- `charliecloud`
  - A generic configuration profile to be used with [Charliecloud](https://charliecloud.io/)
- `apptainer`
  - A generic configuration profile to be used with [Apptainer](https://apptainer.org/)
- `wave`
  - A generic configuration profile to enable [Wave](https://seqera.io/wave/) containers. Use together with one of the above (requires Nextflow `24.03.0-edge` or later).
- `conda`
  - A generic configuration profile to be used with [Conda](https://conda.io/docs/). Please only use Conda as a last resort i.e. when it's not possible to run the pipeline with Docker, Singularity, Podman, Shifter, Charliecloud, or Apptainer.

### `-resume`

Specify this when restarting a pipeline. Nextflow will use cached results from any pipeline steps where the inputs are the same, continuing from where it got to previously. For input to be considered the same, not only the names must be identical but the files' contents as well. For more info about this parameter, see [this blog post](https://www.nextflow.io/blog/2019/demystifying-nextflow-resume.html).

You can also supply a run name to resume a specific run: `-resume [run-name]`. Use the `nextflow log` command to show previous run names.

### `-c`

Specify the path to a specific config file (this is a core Nextflow command). See the [nf-core website documentation](https://nf-co.re/usage/configuration) for more information.

## Custom configuration

### Resource requests

Whilst the default requirements set within the pipeline will hopefully work for most people and with most input data, you may find that you want to customise the compute resources that the pipeline requests. Each step in the pipeline has a default set of requirements for number of CPUs, memory and time. For most of the pipeline steps, if the job exits with any of the error codes specified [here](https://github.com/nf-core/rnaseq/blob/4c27ef5610c87db00c3c5a3eed10b1d161abf575/conf/base.config#L18) it will automatically be resubmitted with higher resources request (2 x original, then 3 x original). If it still fails after the third attempt then the pipeline execution is stopped.

To change the resource requests, please see the [max resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#set-max-resources) and [customise process resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#customize-process-resources) section of the nf-core website.

### Custom Containers

In some cases, you may wish to change the container or conda environment used by a pipeline steps for a particular tool. By default, nf-core pipelines use containers and software from the [biocontainers](https://biocontainers.pro/) or [bioconda](https://bioconda.github.io/) projects. However, in some cases the pipeline specified version maybe out of date.

To use a different container from the default container or conda environment specified in a pipeline, please see the [updating tool versions](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#update-tool-versions) section of the nf-core website.

### Custom Tool Arguments

A pipeline might not always support every possible argument or option of a particular tool used in pipeline. Fortunately, nf-core pipelines provide some freedom to users to insert additional parameters that the pipeline does not include by default.

## Running in the background

Nextflow handles job submissions and supervises the running jobs. The Nextflow process must run until the pipeline is finished.

The Nextflow `-bg` flag launches Nextflow in the background, detached from your terminal so that the workflow does not stop if you log out of your session. The logs are saved to a file.

Alternatively, you can use `screen` / `tmux` or similar tool to create a detached session which you can log back into at a later time.
Some HPC setups also allow you to run nextflow within a cluster job submitted your job scheduler (from where it submits more jobs).

## Nextflow memory requirements

In some cases, the Nextflow Java virtual machines can start to request a large amount of memory.
We recommend adding the following line to your environment to limit this (typically in `~/.bashrc` or `~./bash_profile`):

```bash
NXF_OPTS='-Xms1g -Xmx4g'
```
