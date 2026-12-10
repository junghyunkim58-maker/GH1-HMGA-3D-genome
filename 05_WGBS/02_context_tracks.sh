#!/usr/bin/env bash
set -euo pipefail
# Usage: bash 02_context_tracks.sh ALIGNMENT_ROOT CHROM_SIZES OUTPUT_DIR
export LC_ALL=C
root=$(realpath "$1"); sizes=$(realpath "$2"); mkdir -p "$3"; out=$(realpath "$3")
for s in Col0_1 Col0_2 Col0_3 honQ_1 honQ_2 honQ_3; do
 files=("$root/alignment_$s/"*CX_report.txt.gz); [[ ${#files[@]} == 1 && -f ${files[0]} ]]
 for ctx in CG CHG CHH; do
  gzip -dc "${files[0]}" | awk -v C="$ctx" 'BEGIN{OFS="\t"} $6==C && $4+$5>0 {print $1,$2,$4+$5,$4}' | gzip > "$out/${s}_${ctx}.dss.tsv.gz"
  gzip -dc "${files[0]}" | awk -v C="$ctx" 'BEGIN{OFS="\t"} $6==C && $4+$5>0 {print $1,$2-1,$2,100*$4/($4+$5)}' | sort -k1,1 -k2,2n > "$out/${s}.${ctx}.bedGraph"
  bedGraphToBigWig "$out/${s}.${ctx}.bedGraph" "$sizes" "$out/${s}.${ctx}.bw"
 done
done
