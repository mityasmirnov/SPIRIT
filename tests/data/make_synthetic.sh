#!/usr/bin/env bash
# Regenerate the synthetic test study (no real data). Needs spiritqc on PYTHONPATH and bgzip + bcftools on PATH.
#   tests/data/make_synthetic.sh [genotype location written into the sample sheet]
set -euo pipefail
OUT="$(dirname "$0")/synthetic"
AT="${1:-https://raw.githubusercontent.com/mityasmirnov/SPIRIT/v0.1.0/tests/data/synthetic}"
mkdir -p "$OUT"
python3 -m spiritqc.cli simulate --outdir "$OUT" --genotypes-at "$AT"
rm -f "$OUT/somalier.pairs.tsv" "$OUT/somalier.samples.tsv"
bgzip -f "$OUT/dna.vcf" && bcftools index -f "$OUT/dna.vcf.gz"
bgzip -f "$OUT/sites.vcf"
