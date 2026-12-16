# SPIRIT design

SPIRIT (Sample Pairing, Identity, Relatedness and Integrity Testing) checks that every data file of a study belongs to the
individual it is labelled with, and that the individuals relate to each other as recorded. It is a gate for new data:
DNA (exome, genome, genotyping arrays), RNA-seq and proteomics.

## Questions SPIRIT answers

| Check | Question | Inputs | Method (default) |
|---|---|---|---|
| DNA–DNA | Do two DNA files that should be the same individual share a genotype, and do different individuals not? | BAM / CRAM / VCF | somalier fingerprints at common SNPs; relatedness, IBS0, homozygous concordance |
| DNA–RNA | Is the RNA-seq sample from the recorded individual? | DNA BAM / VCF + RNA BAM | somalier on the RNA alignment (expressed common SNPs) |
| RNA–RNA | Are two RNA samples (replicates, re-sequencing) from the same individual? | RNA BAM | somalier |
| array–DNA | Does the genotyping array agree with sequencing? | array VCF + DNA | somalier (array VCF as input) |
| RNA–protein | Is the proteome from the same individual as the RNA? | RNA counts + protein intensities | rank of the expected partner in the gene-wise correlation of standardised expression |
| protein–protein | Are two proteomes (replicates) from the same individual? | protein intensities | replicate correlation against the cohort |
| DNA–protein | Is the proteome from the recorded DNA? | genotypes + protein / peptide z | cis-effect model (planned, phase 2) |
| Sex | Does the molecular sex agree with the recorded sex, per modality? | DNA, RNA, protein | DNA: X heterozygosity + Y depth (somalier); RNA: XIST vs chrY genes; protein: chrY proteins |
| Ancestry | Does the genetic ancestry agree with the record? | DNA | somalier ancestry, projection on a labelled 1000 Genomes reference |
| Relatedness | Do recorded families agree with the genetics? | DNA, pedigree | somalier relatedness against the pedigree |
| Contamination | Is a DNA sample a mixture of two individuals? | BAM / CRAM | somalier CHARR estimate; VerifyBamID2 FREEMIX (optional, SVD reference) |

## Calls

Every expected pair gets one call:

- **MATCH**: the evidence passes the strict threshold (calibrated to a low false-match rate).
- **MISMATCH**: the evidence is below the threshold that almost all true pairs pass.
- **AMBIGUOUS**: in between.
- **NOT TESTABLE**: not enough shared signal (too few sites or genes).

A missing modality is a coverage gap, not an error. SPIRIT reports swaps by type (for example RNA↔protein, DNA↔RNA, or RNA
from a relative): a MISMATCH whose best partner is another sample of the study is reported with that partner.

Conflicts are reported in seven classes:

1. same individual, different genotype;
2. different individuals, same genotype (duplicate or mislabel);
3. recorded parent–child pair that is not first-degree;
4. first-degree relatives across different families;
5. molecular sex differs from the recorded sex;
6. genetic ancestry differs from the record;
7. molecular sex differs between the modalities of one individual.

## Pipeline layout

- nf-core modules used: `somalier/extract`, `somalier/relate`, `somalier/ancestry`, `verifybamid/verifybamid2`
  (optional), `multiqc`.
- Local modules (Python package `spiritqc`, one container): expression matching (RNA–protein, protein–protein),
  expression sex (RNA, protein), cross-modality sex concordance, conflict classes from the somalier pairs and the pedigree, and the final verdict table.
- One sample sheet: one row per data file, with the individual, family, recorded sex, modality and file paths.
- MultiQC report: one section per check, plain-language titles, plus the verdict table.

## Acceptance

- Test profile on synthetic and public data only (simulated swaps, sex flips and mixtures are found; no false calls on
  clean samples).
- Before the first release: parity with the existing private identity checks of the authors' cohort (run privately; only
  aggregate agreement numbers are published).

## Phase 2

DNA–protein cis-effect model; RNA genotype concordance at DNA-called sites; NGSCheckMate / Picard fingerprints as
alternatives; public proteomics cohorts as an external matching test.

## Lessons from the first parity run on a real cohort (2026-12-16)

Aggregate findings that changed the defaults:

- **Expression matching needs hidden-factor removal in real cohorts.** With batch centring only, few RNA–protein pairs
  stood out; removing 20 principal components brought agreement with the established check to 520 of 550 pairs. The
  default is now min(20, samples / 40): none in small studies, where a component can be the replicates themselves.
- **Compare expression only within one condition.** A third of "replicate" proteomes were the same person in another
  treatment or tissue; the optional `condition` column restricts pairs.
- **Relatedness alone over-calls relatives** in a structured, partly consanguineous cohort, and genotype matrices that
  mix read-based calls with VCF-only calls (missing = reference) are not usable for kinship. First-degree pairs are now
  split by IBS0 relative to the cohort's unrelated pairs.
- **One mixed DNA sample looks related to everyone.** Files with excess heterozygosity (robust z > 5) are flagged and
  their pairs are not used as relationship evidence.
- **Sex:** DNA (X heterozygosity) and RNA (XIST, chrY genes) agreed with the established calls wherever both called.
  Protein sex from raw TMT intensities was not reliable (KDM5D, USP9Y and UTY protein groups carry X-paralogue
  peptides; even with Y-specific markers a third of recorded males were called female), so it is opt-in.
- **somalier uses at most 65,535 sites**; a larger sites file is truncated in order, which can drop chrX entirely.
