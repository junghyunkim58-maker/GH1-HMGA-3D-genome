#!/usr/bin/env bash
set -euo pipefail
# Usage: bash 02_replicate_correlation.sh MATRIX_DIR OUTPUT_DIR
m=$1; out=$2
mkdir -p "$out"
for bin in 10000 40000; do
    hicCorrelate --matrices "$m/C1_${bin}_KRcorrected.h5" "$m/C2_${bin}_KRcorrected.h5" \
        "$m/Q1_${bin}_KRcorrected.h5" "$m/Q2_${bin}_KRcorrected.h5" \
        --method pearson --log1p --labels C1 C2 Q1 Q2 --range 10000:2000000 \
        --outFileNameHeatmap "$out/KRcorr_${bin}_heatmap.png" \
        --outFileNameScatter "$out/KRcorr_${bin}_scatter.png" --plotNumbers
done
