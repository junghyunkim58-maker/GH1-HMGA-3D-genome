# =========================================
# DESeq2 pipeline using 5 samples:
# Col0_1, Col0_2, honQ_1, honQ_2, honQ_3
# =========================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
  library(ggrepel)
  library(pheatmap)
  library(RColorBrewer)
})

# -----------------------------
# 1. Read featureCounts output
# -----------------------------
counts_raw <- read.table("gene_counts.txt",
                         header = TRUE,
                         sep = "\t",
                         comment.char = "#",
                         stringsAsFactors = FALSE,
                         check.names = FALSE)

# featureCounts output structure:
# Geneid Chr Start End Strand Length sample1 sample2 ...
count_matrix <- counts_raw[, 7:ncol(counts_raw)]
rownames(count_matrix) <- counts_raw$Geneid
colnames(count_matrix) <- gsub(".sorted.bam", "", colnames(count_matrix), fixed = TRUE)

count_matrix <- as.matrix(count_matrix)
storage.mode(count_matrix) <- "integer"

# -----------------------------
# 2. Keep only 5 samples
# -----------------------------
samples_keep <- c("Col0_1", "Col0_2", "honQ_1", "honQ_2", "honQ_3")
count_matrix <- count_matrix[, samples_keep]

coldata <- data.frame(
  row.names = samples_keep,
  genotype = c("Col0", "Col0", "honQ", "honQ", "honQ")
)

# Set Col0 as reference
coldata$genotype <- factor(coldata$genotype, levels = c("Col0", "honQ"))

# -----------------------------
# 3. Build DESeq2 object
# -----------------------------
dds <- DESeqDataSetFromMatrix(
  countData = count_matrix,
  colData   = coldata,
  design    = ~ genotype
)

# low-count filtering
keep <- rowSums(counts(dds) >= 10) >= 2
dds <- dds[keep, ]

cat("Number of genes after filtering:", nrow(dds), "\n")

# -----------------------------
# 4. Run DESeq2
# -----------------------------
dds <- DESeq(dds)

res <- results(dds, contrast = c("genotype", "honQ", "Col0"))
res <- lfcShrink(dds, coef = "genotype_honQ_vs_Col0", res = res, type = "normal")

res_df <- as.data.frame(res)
res_df$Geneid <- rownames(res_df)

# add annotation columns from featureCounts
anno_df <- counts_raw[, 1:6]
colnames(anno_df)[1] <- "Geneid"

res_df <- merge(res_df, anno_df, by = "Geneid", all.x = TRUE)

# reorder columns
res_df <- res_df[, c("Geneid", "Chr", "Start", "End", "Strand", "Length",
                     "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")]

# sort by adjusted p-value
res_df <- res_df[order(res_df$padj), ]

write.table(res_df,
            file = "DESeq2_all_results_Col0_1_2_vs_honQ_1_2_3.tsv",
            sep = "\t", quote = FALSE, row.names = FALSE)

# -----------------------------
# 5. Define DEG sets
# -----------------------------
# cutoff: padj < 0.05 and |log2FC| >= 0.585
deg_up <- subset(res_df, !is.na(padj) & padj < 0.05 & log2FoldChange >= 0.585)
deg_down <- subset(res_df, !is.na(padj) & padj < 0.05 & log2FoldChange <= -0.585)
deg_all <- subset(res_df, !is.na(padj) & padj < 0.05 & abs(log2FoldChange) >= 0.585)

write.table(deg_up,
            file = "DEG_up_honQ_vs_Col0_5samples_padj0.05_log2FC0.585.tsv",
            sep = "\t", quote = FALSE, row.names = FALSE)

write.table(deg_down,
            file = "DEG_down_honQ_vs_Col0_5samples_padj0.05_log2FC0.585.tsv",
            sep = "\t", quote = FALSE, row.names = FALSE)

write.table(deg_all,
            file = "DEG_all_honQ_vs_Col0_5samples_padj0.05_abslog2FC0.585.tsv",
            sep = "\t", quote = FALSE, row.names = FALSE)

cat("Upregulated DEG:", nrow(deg_up), "\n")
cat("Downregulated DEG:", nrow(deg_down), "\n")
cat("Total DEG:", nrow(deg_all), "\n")

# -----------------------------
# 6. VST for PCA and heatmap
# -----------------------------
vsd <- vst(dds, blind = FALSE)

# -----------------------------
# 7. PCA
# -----------------------------
pca_df <- plotPCA(vsd, intgroup = "genotype", returnData = TRUE)
percentVar <- round(100 * attr(pca_df, "percentVar"))

p_pca <- ggplot(pca_df, aes(PC1, PC2, color = genotype, label = name)) +
  geom_point(size = 4) +
  geom_text_repel(size = 5, max.overlaps = 20) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  ggtitle("PCA: Col0_1, Col0_2 vs honQ_1, honQ_2, honQ_3") +
  theme_bw(base_size = 16)

ggsave("PCA_5samples_DESeq2.pdf", p_pca, width = 7, height = 5)
print(p_pca)

# -----------------------------
# 8. Manual PCA
# -----------------------------
mat_vsd <- assay(vsd)
pca_manual <- prcomp(t(mat_vsd), scale. = FALSE)

pca_manual_df <- data.frame(
  Sample   = rownames(pca_manual$x),
  PC1      = pca_manual$x[,1],
  PC2      = pca_manual$x[,2],
  genotype = coldata[rownames(pca_manual$x), "genotype"]
)

percentVar_manual <- (pca_manual$sdev^2 / sum(pca_manual$sdev^2)) * 100

p_pca_manual <- ggplot(pca_manual_df, aes(x = PC1, y = PC2, color = genotype, label = Sample)) +
  geom_point(size = 4) +
  geom_text_repel(size = 5, max.overlaps = 20) +
  xlab(sprintf("PC1: %.1f%% variance", percentVar_manual[1])) +
  ylab(sprintf("PC2: %.1f%% variance", percentVar_manual[2])) +
  ggtitle("PCA (manual): 5 RNA-seq samples") +
  theme_bw(base_size = 16)

ggsave("PCA_manual_5samples.pdf", p_pca_manual, width = 7, height = 5)
print(p_pca_manual)

write.table(pca_manual_df,
            file = "PCA_coordinates_manual_5samples.tsv",
            sep = "\t", quote = FALSE, row.names = FALSE)
# -----------------------------
# 9. Volcano plot
# -----------------------------
volcano_df <- res_df

# Handle zero and missing adjusted P values
volcano_df$padj_plot <- volcano_df$padj
volcano_df$padj_plot[is.na(volcano_df$padj_plot)] <- 1
volcano_df$padj_plot[volcano_df$padj_plot == 0] <- 1e-300

# category
volcano_df$category <- "NS"
volcano_df$category[!is.na(volcano_df$padj) & volcano_df$padj < 0.05 & volcano_df$log2FoldChange >= 0.585] <- "Up"
volcano_df$category[!is.na(volcano_df$padj) & volcano_df$padj < 0.05 & volcano_df$log2FoldChange <= -0.585] <- "Down"

# Values for the y axis
volcano_df$negLog10Padj <- -log10(volcano_df$padj_plot)

# Select labels from the volcano data
label_up <- volcano_df[volcano_df$category == "Up", ]
label_up <- label_up[order(label_up$padj), ]
label_up <- head(label_up, 10)

label_down <- volcano_df[volcano_df$category == "Down", ]
label_down <- label_down[order(label_down$padj), ]
label_down <- head(label_down, 10)

label_df <- rbind(label_up, label_down)

# Inspect output
print(colnames(label_df))
print(head(label_df[, c("Geneid", "log2FoldChange", "negLog10Padj")]))

p_volcano <- ggplot(volcano_df, aes(x = log2FoldChange, y = negLog10Padj, color = category)) +
  geom_point(alpha = 0.7, size = 1.8) +
  scale_color_manual(values = c("Up" = "red3", "Down" = "blue3", "NS" = "grey70")) +
  geom_vline(xintercept = c(-0.585, 0.585), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  geom_text_repel(
    data = label_df,
    inherit.aes = FALSE,
    aes(x = log2FoldChange, y = negLog10Padj, label = Geneid),
    size = 3.5,
    max.overlaps = 30,
    box.padding = 0.3
  ) +
  xlab("log2 Fold Change (honQ vs Col0)") +
  ylab("-log10 adjusted p-value") +
  ggtitle("Volcano plot: honQ vs Col0 (5 samples)") +
  theme_bw(base_size = 16)

ggsave("Volcano_honQ_vs_Col0_5samples_DESeq2.pdf", p_volcano, width = 8, height = 6)
print(p_volcano)

# -----------------------------
# 10. Sample distance heatmap
# -----------------------------
sample_dists <- dist(t(assay(vsd)))
sample_dist_matrix <- as.matrix(sample_dists)
rownames(sample_dist_matrix) <- colnames(vsd)
colnames(sample_dist_matrix) <- colnames(vsd)

pdf("Sample_distance_heatmap_5samples.pdf", width = 6, height = 5)
pheatmap(sample_dist_matrix,
         clustering_distance_rows = sample_dists,
         clustering_distance_cols = sample_dists,
         col = colorRampPalette(rev(brewer.pal(9, "Blues")))(255),
         main = "Sample-to-sample distances (5 samples)")
dev.off()

# -----------------------------
# 11. Sample correlation heatmap
# -----------------------------
sample_cor <- cor(assay(vsd), method = "pearson")

pdf("Sample_correlation_heatmap_5samples.pdf", width = 6, height = 5)
pheatmap(sample_cor,
         color = colorRampPalette(rev(brewer.pal(9, "RdBu")))(255),
         border_color = NA,
         main = "Sample correlation (vst, 5 samples)")
dev.off()

# -----------------------------
# 12. Heatmap of top DEG
# -----------------------------
top_n <- 50
top_deg_ids <- head(deg_all$Geneid, top_n)

if (length(top_deg_ids) >= 2) {
  mat <- assay(vsd)[top_deg_ids, ]
  mat_scaled <- t(scale(t(mat)))
  mat_scaled[is.na(mat_scaled)] <- 0
  
  annotation_col <- data.frame(
    genotype = coldata$genotype
  )
  rownames(annotation_col) <- rownames(coldata)
  
  pdf("Heatmap_top50_DEG_honQ_vs_Col0_5samples.pdf", width = 8, height = 10)
  pheatmap(mat_scaled,
           annotation_col = annotation_col,
           show_rownames = TRUE,
           show_colnames = TRUE,
           cluster_cols = TRUE,
           cluster_rows = TRUE,
           fontsize_row = 7,
           main = "Top 50 DEG (honQ vs Col0, 5 samples)")
  dev.off()
}

# -----------------------------
# 13. Heatmap of all DEG
# only if DEG count not too large
# -----------------------------
if (nrow(deg_all) > 1 && nrow(deg_all) <= 500) {
  all_deg_ids <- deg_all$Geneid
  mat2 <- assay(vsd)[all_deg_ids, ]
  mat2_scaled <- t(scale(t(mat2)))
  mat2_scaled[is.na(mat2_scaled)] <- 0
  
  annotation_col <- data.frame(
    genotype = coldata$genotype
  )
  rownames(annotation_col) <- rownames(coldata)
  
  pdf("Heatmap_all_DEG_honQ_vs_Col0_5samples.pdf", width = 8, height = 12)
  pheatmap(mat2_scaled,
           annotation_col = annotation_col,
           show_rownames = FALSE,
           show_colnames = TRUE,
           cluster_cols = TRUE,
           cluster_rows = TRUE,
           main = "All DEG (honQ vs Col0, 5 samples)")
  dev.off()
}

# -----------------------------
# 14. Normalized counts output
# -----------------------------
norm_counts <- counts(dds, normalized = TRUE)
norm_counts_df <- as.data.frame(norm_counts)
norm_counts_df$Geneid <- rownames(norm_counts_df)

norm_counts_df <- merge(anno_df, norm_counts_df, by = "Geneid", all.y = TRUE)

write.table(norm_counts_df,
            file = "Normalized_counts_DESeq2_5samples.tsv",
            sep = "\t", quote = FALSE, row.names = FALSE)

# -----------------------------
# 15. Significant DEG with normalized counts
# -----------------------------
sig_counts_df <- merge(deg_all, norm_counts_df, by = "Geneid", all.x = TRUE)

write.table(sig_counts_df,
            file = "DEG_with_normalized_counts_honQ_vs_Col0_5samples.tsv",
            sep = "\t", quote = FALSE, row.names = FALSE)

cat("Analysis complete.\n")
saveRDS(dds, "dds_MOR.rds")
saveRDS(res, "res_MOR.rds")
writeLines(capture.output(sessionInfo()), "sessionInfo.txt")
