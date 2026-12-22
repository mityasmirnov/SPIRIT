# mityasmirnov/spirit

**SPIRIT** (Sample Pairing, Identity, Relatedness and Integrity Testing) checks that every data file of a study belongs to
the individual it is labelled with.

It compares DNA (exome, genome, genotyping arrays), RNA-seq and proteomics files of the same individual, checks the
recorded families, sex and ancestry against the data, and estimates DNA contamination. It is meant as a gate before new
data enter an analysis.

![SPIRIT metro map](docs/images/metro_map.svg)

![SPIRIT overview](docs/figures/spirit_overview.png)

## What it does

Each check names its modality, its tool and whether it runs now (**yes**) or is planned.

| Check | Modality | Method / tool | Runs |
|---|---|---|---|
| **Identity of recorded pairs** | DNA–DNA (exome, genome, repeats), array–DNA | somalier fingerprints: relatedness, IBS0, homozygous concordance | yes |
| | DNA–RNA, RNA–RNA | somalier on RNA alignments (expressed common SNPs); DNA–RNA also from RNA variant calls (`spiritqc dna-rna`, no alignments) | yes |
| | RNA–protein | correlation of standardised expression; the recorded partner must stand out | yes |
| | RNA–RNA, protein–protein | the same correlation within one matrix (within one `condition`) | yes |
| | DNA–protein | genotype against protein / peptide cis effects and rare loss alleles; three-way call (MATCH / MISMATCH / AMBIGUOUS) against the best other proteome; needs a model fitted on your own matched DNA-proteome pairs (`spiritqc dnaprot-*`, option `--dnaprot_prepared` / `--dnaprot_model`) | yes (optional) |
| **Duplicates** (two recorded individuals, one source) | DNA, array | somalier: relatedness ≈ 1 between different individuals | yes |
| | RNA | somalier on RNA alignments (genotype); expression profile (mutual best partners across batches, a check) | yes |
| | protein | expression profile (mutual best partners across batches, a check) | yes |
| **Sex**, per modality | DNA, array | X heterozygosity relative to the autosomes; Y depth where measured | yes |
| | RNA | XIST against chrY genes, two-component mixture | yes |
| | protein | proteins with Y-specific peptides (RPS4Y1, DDX3Y, EIF1AY); lower reliability: a discrepancy is a check; a recorded-male / called-female file is not checked where the matrix calls almost no male (stated in `notes`, thresholds `--protein_sex_min_males`, `--protein_sex_max_male_share`) | yes |
| | across modalities | DNA and RNA sex of one individual must agree; protein sex is compared as a check | yes |
| **Ancestry** | DNA, array, RNA | somalier ancestry: projection onto the labelled 1000 Genomes panel | yes (with a reference panel) |
| | DNA | PCA projection onto 1000 Genomes / HGDP (plink2) | planned |
| | DNA | gnomAD ancestry classifier, run as published | planned |
| | protein | ancestry from protein levels | not applicable until a truth set exists (owner 2026-12-22) |
| **Relatedness and pedigree** | DNA, array | relationships from relatedness + IBS0, against the recorded parents and families; tool selectable with `--relatedness_tool`: KING-robust in plink2 (default), akt kin, plink 1.9 `--genome`, peddy, somalier | yes |
| **Pedigree curation** | DNA, array, sex calls | curated PED file for drawing tools, and a review table of suggested corrections | yes |
| **Contamination** | DNA | excess heterozygosity (possible mixture); somalier CHARR | yes |
| | DNA | VerifyBamID2 FREEMIX (`--verifybamid_svd_prefix`) | yes (optional) |

Every expected pair gets one call: **MATCH**, **AMBIGUOUS**, **MISMATCH** or **NOT TESTABLE** (too little shared
signal). A missing modality is a coverage gap, not an error. When a pair is a MISMATCH, SPIRIT reports the best partner
in the study, so a swap is shown together with its other half. Problems are also reported in nine classes:

1. same individual, different genotype;
2. different individuals, same genotype;
3. recorded parent and child not first-degree;
4. first-degree relatives across families;
5. molecular sex differs from the recorded sex;
6. genetic ancestry differs from the record;
7. molecular sex differs between DNA and RNA of one individual;
8. possible duplicate expression profile: two individuals' files are each other's best partner, strongly and across
   batches (a check; a shared genotype, class 2, confirms a duplicate);
9. protein sex differs from the record or the other modalities (low reliability: a check, not a failure).
10. DNA and proteome do not match (DNA-protein model; only the three-way MISMATCH, an AMBIGUOUS score is not a check).
11. sex-chromosome pattern (possible XXY or X0): confirm by karyotype (a check).
12. DNA-protein mismatch that contradicts matching DNA-RNA and RNA-protein pairs (a check).

Each data file then gets a status: **fail** (a MISMATCH or a conflict of classes 1–7), **check** (AMBIGUOUS, classes 8 and 9,
a possible mixture, or contamination above the threshold) or **pass**. Details: [docs/DESIGN.md](docs/DESIGN.md) and [docs/output.md](docs/output.md).

### How the genotype checks work

Relationships between DNA and array files come from the selected tool (`--relatedness_tool`, default `plink2_king`, the
KING-robust estimator, which is fast and robust to population structure; `akt`, `plink_genome`, `peddy` and `somalier`
are also available). Each tool's output is read into one pair table, so the same rules type the relationships whichever
tool ran. somalier always runs for sex, ancestry and the pairs that involve RNA. Alignments are genotyped at the common
sites (bcftools), VCFs are restricted to them, and the relatedness tools read the merged autosomal matrix.

somalier extracts genotypes at a fixed set of common, well-behaved SNPs from every alignment or VCF and compares all
pairs. Relatedness is about 1 for two files of one individual, about 0.5 for parent and child or full siblings, about 0.25
for second-degree relatives and about 0 for unrelated individuals. SPIRIT calls a recorded same-individual pair MATCH at
relatedness ≥ 0.8 and MISMATCH below 0.5; a pair of different individuals at ≥ 0.8 is a mix-up; recorded parents must
fall between 0.35 and 0.8. RNA covers fewer sites than DNA; pairs with fewer than `--min_sites` shared informative sites
are NOT TESTABLE. Relatedness alone is inflated by population structure and consanguinity, so first-degree pairs are
split by IBS0 (sites where the two are opposite homozygotes) relative to unrelated pairs of the same cohort: about 0
for parent and child, about a quarter for full siblings, about half for second-degree relatives. Sex comes from the X
heterozygosity relative to the autosomes and, where Y sites were measured with depth, the Y depth.
It is computed for DNA and array files only, because RNA shows skewed X inactivation.

### How the pedigree is curated

The recorded pedigree (family, father, mother, sex) is compared with the genetics: relationships from relatedness and
IBS0 between all DNA files, and the molecular sex (agreeing DNA and RNA calls). SPIRIT changes nothing silently. It
writes `spirit.ped`, a standard six-column PED file for drawing tools (kinship2, pedigreejs, Madeline): it keeps the
recorded links, takes the molecular sex only where the record has none, and adds unsampled parents as their own rows.
Next to it, `spirit.pedigree_review.tsv` lists every disagreement with its evidence and a suggestion:

- recorded sex differs from the molecular sex;
- a recorded father who is female, or a mother who is male;
- a recorded parent who is not first-degree;
- parent and child (IBS0 near 0) without a recorded link;
- full siblings (IBS0 near a quarter of the unrelated level) without the same recorded parents;
- first-degree relatives in different families;
- two individuals with one genotype.

### How the expression checks work

Both matrices are log-transformed where needed, standardised per gene (median and MAD) and centred per batch (the
`batch` column of the sample sheet). Every sample of one matrix is correlated with every sample of the other over the
shared genes. For a sample, the correlation with its recorded partner is turned into a robust z-score against its
correlations with all other samples. MATCH needs the best partner to be the recorded individual and z ≥ 4; MISMATCH is
z < 2. Each sample's median is removed first (depth, loading), and after batch centring up to 20 principal
components are removed (min(20, samples / 40); none in studies under 40 samples, where a component can be the replicates
themselves). Files are compared only within one `condition` (tissue, treatment) when the sheet gives it. Sex from
expression uses the chrY genes and XIST (RNA) or the chrY proteins (protein), split into two groups; a cohort of one
sex gives "unknown" rather than a forced split.

## Installation

- **Pipeline:** Nextflow ≥ 25.10 and one of Docker, Singularity / Apptainer or conda. Containers are pinned per process.
  The `spiritqc` image is built from `docker/Dockerfile`
  (`docker build -f docker/Dockerfile -t ghcr.io/mityasmirnov/spiritqc:0.2.0 .`).
- **Python package only:** `pip install git+https://github.com/mityasmirnov/SPIRIT@v0.2.0` (Python ≥ 3.10; numpy, pandas,
  pyarrow). This installs the `spiritqc` command.

## Usage

### Quick start on the synthetic test study

Test run on a synthetic study (no real data; 24 individuals, 76 files, 4 planted errors):

```bash
nextflow run mityasmirnov/spirit -profile test,docker --outdir results
```

Expected output: `results/spiritqc/spirit.samples.tsv` lists 76 files; 63 pass, 3 check and 10 fail. The failures are
the four planted errors and their partners: an RNA swap between two individuals (2 RNA and 2 protein files), a protein
replicate from another individual (3 files), a recorded-sex error (the RNA file; the protein file shows it as a
low-reliability check) and a DNA mix-up (2 files; one also shows the sex error). The other two checks are the RNA and
proteome of the individual whose replicate was mislabelled: their best partner is a file recorded for someone else.

### Your data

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

### Python

The checks run in a small Python package, `spiritqc` (`pip install .`), with one command per pipeline step:
`spiritqc expr-match`, `expr-sex`, `dna`, `verdict` and `simulate`. Tests: `pytest`.

Self-contained example on the synthetic study (one clean pair, one swapped pair):

```python
import pandas as pd
from spiritqc import expr, simulate

st = simulate.study()  # synthetic RNA and protein matrices with planted errors
pairs = pd.DataFrame({"sample_a": ["RNA_SYN05", "RNA_SYN20"], "sample_b": ["PROT_SYN05", "PROT_SYN20"]})
batch = dict(zip(st["sheet"]["sample"], st["sheet"]["batch"]))
res = expr.match(st["rna"], st["protein"], pairs, log_a=True, log_b=False, batch=batch)
print(res[["sample_a", "sample_b", "best_partner", "call"]])
```

Expected output:

```text
    sample_a    sample_b best_partner      call
0  RNA_SYN05  PROT_SYN05   PROT_SYN05     MATCH
1  RNA_SYN20  PROT_SYN20   PROT_SYN21  MISMATCH
```

For your own files, read the matrices with `expr.read_matrix("rna_counts.tsv")` and give the recorded pairs as a table
with the columns `sample_a` and `sample_b`.

## Inputs and outputs

- **Sample sheet:** one row per data file (columns in [docs/usage.md](docs/usage.md#samplesheet-input)).
- **Genotype inputs:** BAM / CRAM / VCF / BCF with index, the reference FASTA, a somalier sites VCF.
- **Expression inputs:** genes × samples matrices (TSV, CSV or parquet), gene symbols in the first column.
- **Outputs:** `spirit.samples.tsv` (one row per file: identity call, predicted sex, contamination, conflicts, status),
  `spirit.pairs.tsv` (one row per checked pair), per-check tables and the MultiQC report. Every column is described in
  [docs/output.md](docs/output.md).

## Data sources

| Source | Version / date | Licence | Redistributed here | Link | Citation |
|---|---|---|---|---|---|
| Synthetic test study (genome, VCF, RNA and protein matrices) | generated by `spiritqc simulate`, 2026-12-14 | MIT (this repository) | raw (synthetic) | [tests/data](tests/data) | this repository |
| Synthetic DNA-protein test study (prepared inputs, a fitted model and a sample sheet with one planted label swap) | generated by `spiritqc simulate --dnaprot`, 2026-12-17 | MIT (this repository) | raw (synthetic) | [tests/data/dnaprot](tests/data/dnaprot) | this repository |
| Synthetic DNA-protein fitting inputs (VCF, site, z-score, person and proteome tables, a sample sheet with one planted label swap) | generated by `spiritqc.simulate.write_dnaprot_inputs`, 2026-12-22 | MIT (this repository) | raw (synthetic) | [tests/data/dnaprot_fit](tests/data/dnaprot_fit) | this repository |
| somalier sites files (GRCh37, GRCh38) | somalier releases | see the somalier repository | none (user downloads) | [brentp/somalier](https://github.com/brentp/somalier) | Pedersen et al. 2020 |
| 1000 Genomes reference panel and labels (ancestry) | as distributed with somalier | see the IGSR data-use statement | none (user downloads) | [IGSR](https://www.internationalgenome.org) | 1000 Genomes Project Consortium 2015 |

No patient or study data are part of this repository.

## Benchmarks

- **Synthetic test study** (24 individuals, 76 files, 4 planted errors): every planted error is found and no clean file
  is flagged (`-profile test`, and `pytest`).
- Benchmarks on public data will be added here.

## Citation

Please cite SPIRIT with the metadata in [CITATION.cff](CITATION.cff) (GitHub shows "Cite this repository"), or copy:

> Smirnov D. SPIRIT: Sample Pairing, Identity, Relatedness and Integrity Testing (version 0.1.0) [software]. 2026.
> https://github.com/mityasmirnov/SPIRIT

```bibtex
@software{smirnov_spirit_2026,
  author  = {Smirnov, Dmitrii},
  title   = {{SPIRIT}: Sample Pairing, Identity, Relatedness and Integrity Testing},
  year    = {2026},
  version = {0.1.0},
  url     = {https://github.com/mityasmirnov/SPIRIT},
  license = {MIT}
}
```

Use the version you ran (`spiritqc --version`, or the release tag). A persistent identifier (DOI) will be added with the first complete release.

### References

The tools SPIRIT uses are listed with DOIs in [CITATIONS.md](CITATIONS.md): Nextflow, nf-core, somalier, CHARR,
MultiQC, the 1000 Genomes Project, and the packaging tools. The pipeline is built with the [nf-core](https://nf-co.re)
template:

> Ewels PA, Peltzer A, Fillinger S, et al. The nf-core framework for community-curated bioinformatics pipelines.
> Nat Biotechnol. 2020;38(3):276-278. doi: [10.1038/s41587-020-0439-x](https://dx.doi.org/10.1038/s41587-020-0439-x).

## Licence

MIT, see [LICENSE](LICENSE).

## Contributing and contact

Issues and pull requests are welcome on GitHub. SPIRIT is written by Dmitrii Smirnov.

## Why the name

A spirit is what stays the same in every form a person takes: genome, transcriptome, proteome. SPIRIT checks that it
does.
