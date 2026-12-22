#!/usr/bin/env bash
# Regenerate the RNA variant calls of the synthetic study for tests/dnarna.nf.test (no real data): one sparse VCF per RNA sample that
# matches tests/data/synthetic/dna.vcf.gz; the two RNA samples of the planted swap carry each other's calls; one file is a BCF.
# The sample sheet writes TESTDATA/ for the directory tests/data (the test puts the path of the checkout there).
# Needs spiritqc on PYTHONPATH and bgzip + bcftools on PATH.
set -euo pipefail
HERE="$(dirname "$0")"
OUT="$HERE/dnarna"
TMP="$(mktemp -d)"
python3 -m spiritqc.cli simulate --outdir "$TMP" --genotypes-at TESTDATA/synthetic --rna-calls-at TESTDATA/dnarna
gzip -dc "$HERE/synthetic/dna.vcf.gz" | cmp - "$TMP/dna.vcf"   # the calls must belong to the committed DNA VCF
mkdir -p "$OUT"
for v in "$TMP"/RNA_*.vcf; do
    bgzip -f "$v"
    bcftools index -f -t "$v.gz"
    mv "$v.gz" "$v.gz.tbi" "$OUT/"
done
bcftools view --no-version -Ob -o "$OUT/RNA_SYN05.bcf" "$OUT/RNA_SYN05.vcf.gz"   # one file as BCF: the pipeline converts it for spiritqc
bcftools index -f "$OUT/RNA_SYN05.bcf"
rm "$OUT/RNA_SYN05.vcf.gz" "$OUT/RNA_SYN05.vcf.gz.tbi"
sed 's#RNA_SYN05\.vcf\.gz\.tbi#RNA_SYN05.bcf.csi#; s#RNA_SYN05\.vcf\.gz#RNA_SYN05.bcf#' "$TMP/samplesheet.csv" > "$OUT/samplesheet.csv"
rm -r "$TMP"
