#!/usr/bin/env bash
set -euo pipefail
# Input: original promoters_2kb.bed (gene ID in final column), and one-ID-per-line DEG lists.
f=loops_5kb_clustered_presence_tol5kb.tsv
awk 'NR==1 || ($8+$9>=1 && $10+$11==0)' "$f" > WT_specific_loops_tol5kb.tsv
awk 'NR==1 || ($10+$11>=1 && $8+$9==0)' "$f" > honQ_specific_loops_tol5kb.tsv
awk 'NR==1 || ($8+$9>=1 && $10+$11>=1)' "$f" > shared_loops_tol5kb.tsv
for group in WT honQ shared; do
  case $group in shared) input=shared_loops_tol5kb.tsv;; *) input=${group}_specific_loops_tol5kb.tsv;; esac
  awk 'NR>1{print $2,$3,$4,$1"_A1"}' OFS='\t' "$input" > "${group}_A1.bed"
  awk 'NR>1{print $5,$6,$7,$1"_A2"}' OFS='\t' "$input" > "${group}_A2.bed"
  cat "${group}_A1.bed" "${group}_A2.bed" > "${group}_allAnchors.bed"
  bedtools intersect -a "${group}_allAnchors.bed" -b promoters_2kb.bed -wa -wb > "${group}_anchor_promoters.tsv"
  awk '{print $NF}' "${group}_anchor_promoters.tsv" | sed 's/^gene://' | sort -u > "${group}_loop_genes_tol5kb.txt"
  for direction in up down; do
    grep -Fxf "honQ_${direction}_DEG_ids.txt" "${group}_loop_genes_tol5kb.txt" > "${group}_loop_${direction}DEG_tol5kb.txt" || test "$?" -eq 1
  done
done
