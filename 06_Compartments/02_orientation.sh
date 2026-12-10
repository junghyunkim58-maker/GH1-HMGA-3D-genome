#!/usr/bin/env bash
set -euo pipefail
# Arguments: H3K4me3, H3K27me3, H3K9me2 bigWig paths.
for s in C1 C2 Q1 Q2; do
  multiBigwigSummary bins --bwfiles "${s}_PC1.bw" "${1:?}" "${2:?}" "${3:?}" --binSize 20000 --outFileName "${s}_PC1_vs_marks.npz"
  plotCorrelation --corData "${s}_PC1_vs_marks.npz" --corMethod spearman --whatToPlot heatmap --plotFile "${s}_PC1_vs_marks_heatmap.pdf" --outFileCorMatrix "${s}_corr_matrix.tsv"
done
for s in C1 Q1 Q2; do
  multiBigwigSummary bins --bwfiles C2_PC1.bw "${s}_PC1.bw" --binSize 20000 --outFileName "C2_${s}_corr.npz"
  plotCorrelation --corData "C2_${s}_corr.npz" --corMethod spearman --whatToPlot scatterplot --plotFile "C2_${s}_scatter.png" --outFileCorMatrix "C2_${s}_corr.tsv"
done
# Recorded orientation choice; not an automatic inference from correlations.
bigwigCompare -b1 C1_PC1.bw -b2 C1_PC1.bw --operation second --scaleFactors 0:-1 -o C1_PC1_flipped.bw
