#!/usr/bin/env bash
set -euo pipefail
# Supply verified final boundary BED and genotype separation-score bigWigs.
# Usage: bash 06_separation_profiles.sh boundaries.bed WT.bw honQ.bw peri.bed prefix
bed=$1; wt=$2; q=$3; peri=$4; prefix=$5
bedtools intersect -u -a "$bed" -b "$peri" > "${prefix}_peri.bed"
bedtools intersect -v -a "$bed" -b "$peri" > "${prefix}_nonperi.bed"
for region in "$bed" "${prefix}_peri.bed" "${prefix}_nonperi.bed"; do
 name=${region%.bed}
 computeMatrix reference-point --referencePoint center -S "$wt" "$q" -R "$region" -a 10000 -b 10000 --binSize 250 --missingDataAsZero --skipZeros --samplesLabel WT honQ -out "${name}_sepscore.gz"
 plotProfile -m "${name}_sepscore.gz" -out "${name}_sepscore.pdf" --perGroup --samplesLabel Col-0 honQ --yAxisLabel TAD_separation_score --refPointLabel center --plotHeight 6 --plotWidth 10 --colors black red
done
