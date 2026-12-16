# mityasmirnov/spirit: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v0.1.0dev - [unreleased<!-- TODO nf-core: replace with date on release -->]

Initial release of mityasmirnov/spirit, created with the [nf-core](https://nf-co.re/) template.

### `Added`

- Sample sheet with individual, family, parents, recorded sex, modality, batch and ancestry per data file.
- Genotype checks with somalier (extract, relate, ancestry): pair calls for DNA–DNA, DNA–RNA, RNA–RNA and array–DNA,
  relatedness against the pedigree, DNA sex, CHARR contamination, six conflict classes.
- Expression checks: RNA–protein, protein–protein and RNA–RNA matching by batch-centred correlation with a robust
  z-score; sex from RNA (chrY genes, XIST) and protein (chrY proteins).
- Verdict per data file and per pair; MultiQC tables.
- Optional VerifyBamID2 contamination estimate (FREEMIX) beside somalier's CHARR; test on public nf-core data.
- Python package `spiritqc` with its container and conda environment; synthetic test study (`-profile test`).

### `Fixed`

### `Dependencies`

- somalier 0.3.6 (nf-core modules), MultiQC, Python ≥ 3.10 with numpy, pandas, pyarrow.
- Image `ghcr.io/mityasmirnov/spiritqc:0.1.0dev`, digest `sha256:3c819484d9db482be8fb344299ca5c5fbedffecd3d157395ac9b56766c2009ab` (pushed 2026-12-14).

### `Deprecated`
