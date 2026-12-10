#!/usr/bin/env bash
set -euo pipefail
# Usage: bash 01_call_TADs.sh MATRIX_DIR OUTPUT_DIR
matrix=$(cd "$1" && pwd); mkdir -p "$2"; cd "$2"
for s in C1 C2 Q1 Q2; do
  hicFindTADs -m "$matrix/${s}_1000_KRcorrected.h5" --outPrefix "${s}_TADs_1kb" \
    --minDepth 3000 --maxDepth 30000 --step 1000 --thresholdComparisons 0.05 \
    --delta 0.01 --correctForMultipleTesting fdr -p 8
done
