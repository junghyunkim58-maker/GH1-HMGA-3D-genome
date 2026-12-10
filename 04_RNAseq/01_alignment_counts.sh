#!/usr/bin/env bash
set -euo pipefail
# Run in an analysis directory. Supply absolute paths to raw FASTQs, FASTA and GTF.
raw=${1:?FASTQ directory required}
fasta=${2:?TAIR10 FASTA required}
gtf=${3:?TAIR10 release 62 GTF required}
mkdir -p trimmed
samples=(Col0_1 Col0_2 Col0_3 honQ_1 honQ_2 honQ_3)
ids=(CR1_S10 CR2_S11 CR3_S12 QR1_S13 QR2_S14 QR3_S15)
hisat2-build "$fasta" TAIR10.index
for i in "${!samples[@]}"; do
  s=${samples[$i]}; id=${ids[$i]}
  fastp -i "$raw/${id}_R1_001.fastq.gz" -I "$raw/${id}_R2_001.fastq.gz" -o "trimmed/trimmed_${s}_R1.fastq.gz" -O "trimmed/trimmed_${s}_R2.fastq.gz" -h "${s}_fastp.html" -j "${s}_fastp.json"
  hisat2 -p 8 --dta -x TAIR10.index -1 "trimmed/trimmed_${s}_R1.fastq.gz" -2 "trimmed/trimmed_${s}_R2.fastq.gz" -S "$s.sam" --rna-strandness RF -t 2> "$s.hisat2.log"
  samtools view -b -S "$s.sam" > "$s.bam"
  samtools sort "$s.bam" -o "$s.sorted.bam"
  samtools index "$s.sorted.bam"
done
# Preserve the original featureCounts v2.1.1 command options.
featureCounts -T 8 -p -a "$gtf" -o gene_counts.txt Col0_1.sorted.bam Col0_2.sorted.bam Col0_3.sorted.bam honQ_1.sorted.bam honQ_2.sorted.bam honQ_3.sorted.bam
