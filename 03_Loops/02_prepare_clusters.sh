#!/usr/bin/env bash
set -euo pipefail
for s in C1 C2 Q1 Q2; do
  awk -v s="$s" 'BEGIN{OFS="\t"}{print $1,$2,$3,$4,$5,$6,$11,s}' "${s}_loops_5kb_highconf.tsv"
done > all_loops_5kb_with_sample.bedpe
