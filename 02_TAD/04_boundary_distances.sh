#!/usr/bin/env bash
set -euo pipefail
# Usage: bash 04_boundary_distances.sh TAD_DIR PERICENTROMERE_BED
peri=$(realpath "$2"); cd "$1"
for mark in H3K27me3 H3K4me3 H3K9me2; do
  for g in WT honQ; do
    awk 'BEGIN{OFS="\t"}{print $1,$2,$2+1; print $1,$3-1,$3}' "${g}_consensus_TADs_${mark}_f0.5.bed" | awk 'BEGIN{OFS="\t"}{c=int(($2+$3)/2);print $1,c-500,c+500}' | sort -k1,1 -k2,2n > "${g}_${mark}_boundaries_1kb.bed"
  done
  for g in WT honQ; do
    if [[ $g == WT ]]; then other=honQ; else other=WT; fi
    a="${g}_${mark}_boundaries_1kb.bed"; b="${other}_${mark}_boundaries_1kb.bed"
    bedtools closest -a "$a" -b "$b" -d > "${g}_${mark}_closest.tsv"
    awk '{print $NF}' "${g}_${mark}_closest.tsv" > "${g}_${mark}_distances.txt"
    for region in peri nonperi; do
      if [[ $region == peri ]]; then flag=-u; else flag=-v; fi
      bedtools intersect "$flag" -a "$a" -b "$peri" > "${g}_${mark}_${region}.bed"
      bedtools closest -a "${g}_${mark}_${region}.bed" -b "$b" -d > "${g}_${mark}_${region}_closest.tsv"
    done
  done
done
