#!/usr/bin/env bash
set -euo pipefail
# Later recorded orientation branch; verify final tracks before use.
for s in Q1 Q2; do
 bigwigCompare -b1 "${s}_PC1.bw" -b2 "${s}_PC1.bw" --operation second --scaleFactors 0:-1 -o "${s}_PC1_flipped.bw"
done
bigwigCompare -b1 C1_PC1_flipped.bw -b2 C2_PC1.bw --operation mean --scaleFactors 1:1 -o WT_PC1_mean.bw
bigwigCompare -b1 Q1_PC1_flipped.bw -b2 Q2_PC1_flipped.bw --operation mean --scaleFactors 1:1 -o honQ_PC1_mean2.bw
bigwigCompare -b1 WT_PC1_mean.bw -b2 honQ_PC1_mean2.bw --operation subtract --scaleFactors 1:1 -o delta_PC1_WT_minus_honQ2.bw
bigWigToBedGraph WT_PC1_mean.bw WT_PC1_mean.bedGraph
bigWigToBedGraph honQ_PC1_mean2.bw honQ_PC1_mean2.bedGraph
# Guard against mismatched intervals before using the original row-wise classification.
paste WT_PC1_mean.bedGraph honQ_PC1_mean2.bedGraph | awk 'NF!=8 || $1!=$5 || $2!=$6 || $3!=$7 {bad=1} END{exit bad}' || { echo 'PC1 intervals differ; verify original bin alignment before classification.' >&2; exit 1; }
paste WT_PC1_mean.bedGraph honQ_PC1_mean2.bedGraph | awk 'BEGIN{OFS="\t"}{wt=$4;q=$8; a=(wt>=0?"A":"B"); b=(q>=0?"A":"B"); cls=(a==b?a b:a "to" b); print $1,$2,$3,cls,wt,q}' > compartment_switch_20kb2.bed
