#!/usr/bin/env bash
set -euo pipefail
# Usage: bash 01_matrix_processing.sh WT_MATRIX_DIR QUAD_MATRIX_DIR OUTPUT_DIR
# Input directories are HiC-Pro hic_results/matrix directories.
wt=$1; quad=$2; out=$3
mkdir -p "$out"
for sample in C1 C2 Q1 Q2; do
    case "$sample" in C*) base=$wt;; Q*) base=$quad;; esac
    for bin in 500 1000 2500 5000 10000 20000 40000 100000; do
        input="$base/$sample/raw/$bin/${sample}_${bin}"
        prefix="$out/${sample}_${bin}"
        hicConvertFormat --matrices "${input}.matrix" --inputFormat hicpro \
            --outFileName "${prefix}.h5" --outputFormat h5 --bedFileHicpro "${input}_abs.bed"
        hicCorrectMatrix correct --matrix "${prefix}.h5" --correctionMethod KR \
            --outFileName "${prefix}_KRcorrected.h5"
        hicTransform --matrix "${prefix}_KRcorrected.h5" \
            --outFileName "${prefix}_KR_oe_lieberman.h5" --method obs_exp_lieberman
    done
done
