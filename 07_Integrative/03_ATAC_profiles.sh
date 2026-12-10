#!/usr/bin/env bash
set -euo pipefail
# Inputs: summit BED (1 bp), nuclear bound/unbound boundary BEDs (1 kb).
# Run separately for each dataset with chromosome naming harmonized beforehand.
# Usage: bash 03_ATAC_profiles.sh prefix summit.bed bound.bed unbound.bed track1.bw [track2.bw]
prefix=$1; summit=$2; bound=$3; unbound=$4; shift 4
computeMatrix reference-point --referencePoint center -R "$summit" -S "$@" -b 2000 -a 2000 --binSize 20 --sortRegions keep -p 8 -o "${prefix}_summits.gz"
plotHeatmap -m "${prefix}_summits.gz" -out "${prefix}_summits.pdf" --colorMap Reds --sortRegions descend --sortUsing mean
computeMatrix reference-point --referencePoint center -R "$bound" "$unbound" -S "$@" -b 5000 -a 5000 --binSize 50 --sortRegions keep -p 8 -o "${prefix}_boundaries.gz"
plotProfile -m "${prefix}_boundaries.gz" -out "${prefix}_boundaries.pdf"
cat "$bound" "$unbound" > "${prefix}_boundary_windows.bed"
multiBigwigSummary BED-file --BED "${prefix}_boundary_windows.bed" -b "$@" -o "${prefix}_boundary_quantification.npz" --outRawCounts "${prefix}_boundary_quantification.tab"
