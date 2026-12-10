# RNA-seq analysis

Inputs: paired FASTQs, TAIR10 reference FASTA and Ensembl Plants release 62 GTF, or the existing featureCounts gene_counts.txt. Run scripts in a writable analysis directory. Required software: fastp, HISAT2, SAMtools, Subread featureCounts v2.1.1, R with DESeq2, edgeR, ggplot2, ggrepel, pheatmap and RColorBrewer.

1. `bash /path/to/01_alignment_counts.sh /path/to/fastq /path/to/reference.fa /path/to/annotation.gtf`
2. `Rscript /path/to/02_DESeq2.R`
3. `Rscript /path/to/03_normalization_comparison.R`

Col0_3 is excluded from differential expression analysis as described in the manuscript. The original featureCounts command used `-p` without `--countReadPairs`; do not change this when reproducing the original count matrix. The DESeq2 script is adapted from the archived five-sample script, replacing its initial twofold threshold with the final rounded log2 threshold of 0.585 (approximately 1.5-fold). Plot labels and missing-value handling were cleaned up. The normalization comparison is reconstructed from the revision analysis description, not a byte-for-byte copy of the original revision script.

Expected revision DEG counts (up/down): MOR 850/1375; TMM 872/1347; UQ 834/1383. These are checkpoints from the recorded analysis, not results of a new run. Confirm against the archived outputs before release. GO/KEGG enrichment and final normalization figure scripts are not included pending verification of the original settings. R scripts have not been executed in this environment.

## Additional source-audited material
Supplementary normalization comparison: 04_revision_normalization_figures.R retains the final Revision.R block, with input initialization and package installation removed. It is an alternative standalone workflow to 03_normalization_comparison.R, not a subsequent step. GO/KEGG final settings remain unverified.
