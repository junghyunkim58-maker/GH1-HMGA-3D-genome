#!/usr/bin/env bash
set -euo pipefail
# Usage: bash 01_preprocessing.sh FASTQ_DIR GENOME_DIR OUTPUT_DIR
raw=$(realpath "$1"); genome=$(realpath "$2"); mkdir -p "$3"; out=$(realpath "$3")
mkdir -p "$out/trimmed"
bismark_genome_preparation --bowtie2 "$genome"
samples=(Col0_1 Col0_2 Col0_3 honQ_1 honQ_2 honQ_3)
prefixes=(CM1_S1 CM2_S2 CM3_S3 QM1_S4 QM2_S5 QM3_S6)
for i in "${!samples[@]}"; do
 p=${prefixes[$i]}; s=${samples[$i]}
 trim_galore --paired "$raw/${p}_R1_001.fastq.gz" "$raw/${p}_R2_001.fastq.gz" --illumina --gzip --cores 8 --path_to_cutadapt "$(command -v cutadapt)" --output_dir "$out/trimmed"
 bismark --genome "$genome" -1 "$out/trimmed/${p}_R1_001_val_1.fq.gz" -2 "$out/trimmed/${p}_R2_001_val_2.fq.gz" -o "$out/alignment_$s"
 (cd "$out/alignment_$s"; deduplicate_bismark --paired --bam "${p}_R1_001_val_1_bismark_bt2_pe.bam"; bismark_methylation_extractor --gzip --bedGraph --CX --cytosine_report --genome_folder "$genome" --no_overlap --multicore 8 --buffer_size 10G "${p}_R1_001_val_1_bismark_bt2_pe.deduplicated.bam")
done
