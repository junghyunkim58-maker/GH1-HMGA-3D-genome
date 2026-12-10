#!/usr/bin/env bash
set -euo pipefail
# Usage: bash 03_differential_contact_maps.sh MATRIX_DIR OUTPUT_DIR
m=$1; out=$2
mkdir -p "$out"
for sample in C1 C2 Q1 Q2; do
    test -f "$m/${sample}_40000_KR_oe_lieberman.h5"
done
hicSumMatrices --matrices "$m/C1_40000_KR_oe_lieberman.h5" "$m/C2_40000_KR_oe_lieberman.h5" \
    --outFileName "$out/WT_40kb_KR_OE_sum.h5"
hicSumMatrices --matrices "$m/Q1_40000_KR_oe_lieberman.h5" "$m/Q2_40000_KR_oe_lieberman.h5" \
    --outFileName "$out/honQ_40kb_KR_OE_sum.h5"
hicCompareMatrices --matrices "$out/honQ_40kb_KR_OE_sum.h5" "$out/WT_40kb_KR_OE_sum.h5" \
    --operation log2ratio --outFileName "$out/honQ_over_WT_40kb_KR_OE_log2ratio.h5"
# Within-genotype comparisons added during revision.
for pair in C1:C2 Q1:Q2; do
    a=${pair%:*}; b=${pair#*:}
    hicCompareMatrices --matrices "$m/${a}_40000_KR_oe_lieberman.h5" "$m/${b}_40000_KR_oe_lieberman.h5" \
        --operation log2ratio --outFileName "$out/${a}_over_${b}_40kb_KR_OE_log2ratio.h5"
done
for comparison in honQ_over_WT C1_over_C2 Q1_over_Q2; do
    for chr in chr1 chr2 chr3 chr4 chr5; do
        hicPlotMatrix --matrix "$out/${comparison}_40kb_KR_OE_log2ratio.h5" \
            --region "$chr" --colorMap coolwarm --vMin -1 --vMax 1 --dpi 300 \
            --outFileName "$out/${comparison}_40kb_KR_OE_log2ratio_${chr}.pdf"
    done
done
