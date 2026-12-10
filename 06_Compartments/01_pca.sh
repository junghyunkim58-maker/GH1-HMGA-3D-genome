#!/usr/bin/env bash
set -euo pipefail
# Run from the output directory; argument is the directory containing KR matrices.
input=${1:?Provide KR matrix directory}
for s in C1 C2 Q1 Q2; do
  hicTransform --matrix "$input/${s}_20000_KRcorrected.h5" --outFileName "${s}_20000_KR_OE.h5" --method obs_exp
  hicPCA --matrix "${s}_20000_KR_OE.h5" --outputFileName "${s}_PC1.bw" --format bigwig --whichEigenvectors 1
done
