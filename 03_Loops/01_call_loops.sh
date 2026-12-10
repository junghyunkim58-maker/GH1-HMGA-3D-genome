#!/usr/bin/env bash
set -euo pipefail
# Run in a working directory containing the KR-corrected H5 matrices.
for kb in 5 10 20; do
  case $kb in 5) cutoff=0.35;; 10) cutoff=0.4;; 20) cutoff=0.45;; esac
  for s in C1 C2 Q1 Q2; do
    hicConvertFormat --matrices "${s}_$((kb*1000))_KRcorrected.h5" --inputFormat h5 --outputFormat cool --outFileName "${s}_${kb}kb_KR.cool"
    chromosight detect --pattern loops --pearson=auto --min-dist=0 --max-dist=auto --threads 8 "${s}_${kb}kb_KR.cool" "${s}_loops_${kb}kb"
    awk -v c="$cutoff" 'NR>1 && $11>c' "${s}_loops_${kb}kb.tsv" > "${s}_loops_${kb}kb_highconf.tsv"
  done
done
wc -l *_highconf.tsv
