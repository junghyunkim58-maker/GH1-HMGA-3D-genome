#!/usr/bin/env bash
set -euo pipefail
# Usage: bash 03_conversion_efficiency.sh ALIGNMENT_ROOT OUTPUT_TSV
root=$1
printf 'Sample\tMethylated_C\tUnmethylated_C\tTotal_C\tNon_conversion_rate_pct\tConversion_efficiency_pct\n' > "$2"
for s in Col0_1 Col0_2 Col0_3 honQ_1 honQ_2 honQ_3; do
 files=("$root/alignment_$s/"*CX_report.txt.gz); [[ ${#files[@]} == 1 && -f ${files[0]} ]]
 gzip -dc "${files[0]}" | awk -v sample="$s" '$1=="Pt" {m+=$4;u+=$5} END {t=m+u;if(t>0) printf "%s\t%.0f\t%.0f\t%.0f\t%.4f\t%.4f\n",sample,m,u,t,100*m/t,100*u/t;else printf "%s\tNA\tNA\t0\tNA\tNA\n",sample}' >> "$2"
done
