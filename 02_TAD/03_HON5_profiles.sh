#!/usr/bin/env bash
set -euo pipefail
# Usage: bash 03_HON5_profiles.sh TAD_DIR HON5_BIGWIG
bw=$(realpath "$2"); cd "$1"
for mark in 1kb H3K27me3 H3K4me3 H3K9me2; do
  computeMatrix scale-regions -S "$bw" -R "WT_consensus_TADs_${mark}_f0.5.bed" \
    --regionBodyLength 20000 -a 10000 -b 10000 --binSize 1000 --missingDataAsZero --skipZeros \
    --samplesLabel HON5 --startLabel left --endLabel right -out "HON5_${mark}.gz" --outFileNameMatrix "HON5_${mark}.tab"
  plotHeatmap -m "HON5_${mark}.gz" -out "HON5_${mark}.pdf" --zMax 20 --colorMap RdBu_r \
    --startLabel left --endLabel right --yAxisLabel ChIP_signals --samplesLabel HON5 --legendLocation none --heatmapHeight 20 --heatmapWidth 6
done
