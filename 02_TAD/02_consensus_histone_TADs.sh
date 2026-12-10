#!/usr/bin/env bash
set -euo pipefail
# Usage: bash 02_consensus_histone_TADs.sh TAD_DIR CHIP_DIR
chip=$(cd "$2" && pwd); cd "$1"
for spec in 'H3K27me3 GSM7075963 1.15' 'H3K4me3 GSM7075962 1.5' 'H3K9me2 GSM7075960 0.66'; do
  read -r mark accession threshold <<< "$spec"
  bigWigToBedGraph "$chip/${accession}_${mark}.bw" "${mark}.bedgraph"
  awk -v t="$threshold" '$4>t' "${mark}.bedgraph" > "${mark}_enriched.bed"
  for s in C1 C2 Q1 Q2; do
    bedtools intersect -a "${s}_TADs_1kb_domains.bed" -b "${mark}_enriched.bed" -u > "${s}_TADs_${mark}_enriched.bed"
  done
  bedtools intersect -a "C1_TADs_${mark}_enriched.bed" -b "C2_TADs_${mark}_enriched.bed" -f 0.5 -r > "WT_consensus_TADs_${mark}_f0.5.bed"
  bedtools intersect -a "Q1_TADs_${mark}_enriched.bed" -b "Q2_TADs_${mark}_enriched.bed" -f 0.5 -r > "honQ_consensus_TADs_${mark}_f0.5.bed"
done
bedtools intersect -a C1_TADs_1kb_domains.bed -b C2_TADs_1kb_domains.bed -f 0.5 -r > WT_consensus_TADs_1kb_f0.5.bed
bedtools intersect -a Q1_TADs_1kb_domains.bed -b Q2_TADs_1kb_domains.bed -f 0.5 -r > honQ_consensus_TADs_1kb_f0.5.bed
wc -l *consensus_TADs*f0.5.bed
