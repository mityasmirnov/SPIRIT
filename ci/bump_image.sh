#!/usr/bin/env bash
# Set the spiritqc image tag everywhere it is written (one command for a release):  ci/bump_image.sh 0.2.0
set -euo pipefail
TAG=${1:?tag, e.g. 0.2.0}
cd "$(dirname "$0")/.."
sed -i -E "s#(ghcr.io/mityasmirnov/spiritqc):[A-Za-z0-9._-]+#\1:${TAG}#g" modules/local/spiritqc/*/main.nf nextflow.config nextflow_schema.json docker/Dockerfile README.md
sed -i -E "s#(git\+https://github.com/mityasmirnov/SPIRIT@)v[0-9A-Za-z.]+#\1v${TAG}#g" modules/local/spiritqc/*/environment.yml README.md
grep -rn "spiritqc:" modules/local/spiritqc/*/main.nf | sed 's/.*container/container/' | sort | uniq -c
