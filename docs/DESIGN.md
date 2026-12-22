# SPIRIT design

SPIRIT (Sample Pairing, Identity, Relatedness and Integrity Testing) checks that every data file of a study belongs to the
individual it is labelled with, and that the individuals relate to each other as recorded. It is a gate for new data:
DNA (exome, genome, genotyping arrays), RNA-seq and proteomics.

## Questions SPIRIT answers

The checks, per modality, with their tools and status (implemented or planned), are listed in the README
("What it does"); this note keeps the reasoning.

## Calls

Every expected pair gets one call:

- **MATCH**: the evidence passes the strict threshold (calibrated to a low false-match rate).
- **MISMATCH**: the evidence is below the threshold that almost all true pairs pass.
- **AMBIGUOUS**: in between.
- **NOT TESTABLE**: not enough shared signal (too few sites or genes).

A missing modality is a coverage gap, not an error. SPIRIT reports swaps by type (for example RNA↔protein, DNA↔RNA, or RNA
from a relative): a MISMATCH whose best partner is another sample of the study is reported with that partner.

The twelve conflict classes are listed in the README; 8, 9, 11 and 12 are checks, never failures.

## Pipeline layout

- nf-core modules used: `somalier/extract`, `somalier/relate`, `somalier/ancestry`, `verifybamid/verifybamid2`
  (optional), `multiqc`.
- Local modules (Python package `spiritqc`, one container): expression matching and expression duplicates (RNA–protein,
  RNA–RNA, protein–protein), expression sex (RNA, protein), DNA calls and conflict classes from the somalier pairs,
  pedigree curation (PED + review), cross-modality sex concordance and the final verdict table.
- One sample sheet: one row per data file, with the individual, family, recorded sex, modality and file paths.
- MultiQC report: one section per check, plain-language titles, plus the verdict table.

## Acceptance

- Test profile on synthetic and public data only (simulated swaps, sex flips and mixtures are found; no false calls on
  clean samples).

## Phase 2

DNA–protein cis-effect model; RNA genotype concordance at DNA-called sites; NGSCheckMate / Picard fingerprints as
alternatives; public proteomics cohorts as an external matching test.

## Design notes

- **Expression matching removes hidden factors.** Cell state, culture and run hide the individual signal in larger
  studies; up to 20 principal components are removed after batch centring (min(20, samples / 40); none in small
  studies, where a component can be the replicates themselves).
- **Expression is compared within one condition** (`condition` column): one person's expression differs legitimately
  between treatments and tissues.
- **Relatedness alone over-calls relatives** under population structure and consanguinity; first-degree pairs are split
  by IBS0 relative to the unrelated pairs of the same run. Genotype matrices that fill missing calls with the reference
  allele bias kinship and should not be used.
- **A mixed DNA sample looks related to everyone.** Files with excess heterozygosity (robust z > 5) are flagged and their
  pairs are not used as relationship evidence.
- **Protein sex** uses proteins with Y-specific peptides (RPS4Y1, DDX3Y, EIF1AY); KDM5D, USP9Y and UTY protein groups
  usually share peptides with their X paralogues. It is less reliable than DNA or RNA sex.
- **somalier uses at most 65,535 sites**; a larger sites file is truncated in order, which can drop chrX entirely.

## Protein sex is checked only where it is calibrated

Protein sex (chrY proteins RPS4Y1, DDX3Y, EIF1AY against the other proteins) is a low-reliability call: a discrepancy is a check (class 9), never a failure.
Where the chrY proteins are not detected, almost no recorded-male file is called male and every recorded-male file called female would raise a check
that says nothing. SPIRIT therefore applies the check of a **recorded-male, called-female** protein file only when the matrix is calibrated: with at least
`--protein-sex-min-males` recorded-male protein files (default 20) of which at least `--protein-sex-max-male-share` (default 0.10) are called male. Otherwise the output states
`protein sex not calibrated in this matrix (N recorded males, X % called male): male-recorded / female-called check not applied` in the `notes` column of
`spirit.samples.tsv`. This is **check not applicable, not sex confirmed**: the absence of a check is not a pass. The other direction (recorded female, called male) is always checked.
A leave-one-plex-out calibration of the call is the planned replacement of this rule.

## Decisions (owner, 2026-12-22)

- **Protein ancestry: not applicable** until a truth set (proteomes with known genetic ancestry) exists. SPIRIT does not predict ancestry from protein levels; DNA ancestry (somalier, PCA, gnomAD classifier) is the ancestry check.
- **Compiled kernel (Rust): not adopted.** A measured comparison of a Rust (PyO3) kernel with numba and with vectorised numpy found no hot spot that numpy and pandas fixes do not remove, at a real packaging cost
  (wheels per platform, containers without a compiler). It is re-profiled after the numpy fixes and revisited only if the association scan still dominates a recurring step or real VCF ingest takes more than about ten minutes;
  then as an optional extra with a pure-Python fallback and a 1e-9 parity test.
