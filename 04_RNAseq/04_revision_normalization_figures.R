# Run from directory containing gene_counts.txt.
fc <- read.delim("gene_counts.txt", comment.char="#", check.names=FALSE)
counts <- as.matrix(fc[,c(7,8,10,11,12)])
colnames(counts) <- c("Col0_1","Col0_2","honQ_1","honQ_2","honQ_3")
group <- factor(c("Col0","Col0","honQ","honQ","honQ"),levels=c("Col0","honQ"))
library(DESeq2)
library(edgeR)

# Restore original gene IDs
rownames(counts) <- fc$Geneid
storage.mode(counts) <- "integer"

# Original sample information
coldata <- data.frame(
  row.names = colnames(counts),
  genotype = factor(
    c("Col0", "Col0", "honQ", "honQ", "honQ"),
    levels = c("Col0", "honQ")
  )
)

# Build DESeq2 object
dds_base <- DESeqDataSetFromMatrix(
  countData = counts,
  colData = coldata,
  design = ~ genotype
)

# Original low-count filtering
keep <- rowSums(counts(dds_base) >= 10) >= 2

dds_base <- dds_base[keep, ]

cat("Genes before filtering:", nrow(counts), "\n")
cat("Genes after filtering:", nrow(dds_base), "\n")


dds_MOR <- DESeq(dds_base)

res_MOR <- results(
  dds_MOR,
  contrast = c("genotype", "honQ", "Col0")
)

res_MOR <- lfcShrink(
  dds_MOR,
  coef = "genotype_honQ_vs_Col0",
  res = res_MOR,
  type = "normal"
)

count_DEGs <- function(res, cutoff = 0.585) {
  
  sig <- !is.na(res$padj) & res$padj < 0.05
  
  up <- sum(sig & res$log2FoldChange >= cutoff,
            na.rm = TRUE)
  
  down <- sum(sig & res$log2FoldChange <= -cutoff,
              na.rm = TRUE)
  
  c(
    Up = up,
    Down = down,
    Total = up + down,
    Down_percent = round(100 * down / (up + down), 2)
  )
}

count_DEGs(res_MOR)

counts_filtered <- counts(dds_base)

# DESeq2 median-of-ratios
sf_DESeq2 <- sizeFactors(dds_MOR)

# edgeR object
y <- DGEList(counts = counts_filtered, group = group)

# TMM normalization
y_TMM <- calcNormFactors(y, method = "TMM")

eff_TMM <- y_TMM$samples$lib.size *
  y_TMM$samples$norm.factors

sf_TMM <- eff_TMM / exp(mean(log(eff_TMM)))

# Upper-quartile normalization
y_UQ <- calcNormFactors(y, method = "upperquartile")

eff_UQ <- y_UQ$samples$lib.size *
  y_UQ$samples$norm.factors

sf_UQ <- eff_UQ / exp(mean(log(eff_UQ)))

# Compare normalization factors
norm_comparison <- data.frame(
  Sample = colnames(counts_filtered),
  Genotype = group,
  DESeq2 = sf_DESeq2,
  TMM = sf_TMM,
  Upper_quartile = sf_UQ
)

print(norm_comparison)


dds_TMM <- dds_base

sizeFactors(dds_TMM) <- sf_TMM

dds_TMM <- DESeq(dds_TMM)

res_TMM <- results(
  dds_TMM,
  contrast = c("genotype", "honQ", "Col0")
)

res_TMM <- lfcShrink(
  dds_TMM,
  coef = "genotype_honQ_vs_Col0",
  res = res_TMM,
  type = "normal"
)

dds_UQ <- dds_base

sizeFactors(dds_UQ) <- sf_UQ

dds_UQ <- DESeq(dds_UQ)

res_UQ <- results(
  dds_UQ,
  contrast = c("genotype", "honQ", "Col0")
)

res_UQ <- lfcShrink(
  dds_UQ,
  coef = "genotype_honQ_vs_Col0",
  res = res_UQ,
  type = "normal"
)

DEG_comparison <- rbind(
  DESeq2 = count_DEGs(res_MOR),
  TMM = count_DEGs(res_TMM),
  Upper_quartile = count_DEGs(res_UQ)
)

print(DEG_comparison)

#Step 8. Log₂FC correlation
lfc_comparison <- data.frame(
  Geneid = rownames(res_MOR),
  DESeq2 = res_MOR$log2FoldChange,
  TMM = res_TMM$log2FoldChange,
  Upper_quartile = res_UQ$log2FoldChange
)

cor(
  lfc_comparison[, -1],
  method = "pearson",
  use = "complete.obs"
)

get_DEGs <- function(res, direction, cutoff = 0.585) {
  
  sig <- !is.na(res$padj) & res$padj < 0.05
  
  if (direction == "up") {
    idx <- sig & res$log2FoldChange >= cutoff
  } else {
    idx <- sig & res$log2FoldChange <= -cutoff
  }
  
  rownames(res)[which(idx)]
}

up_sets <- list(
  DESeq2 = get_DEGs(res_MOR, "up"),
  TMM = get_DEGs(res_TMM, "up"),
  UQ = get_DEGs(res_UQ, "up")
)

down_sets <- list(
  DESeq2 = get_DEGs(res_MOR, "down"),
  TMM = get_DEGs(res_TMM, "down"),
  UQ = get_DEGs(res_UQ, "down")
)

common_up <- Reduce(intersect, up_sets)
common_down <- Reduce(intersect, down_sets)

overlap_summary <- data.frame(
  Direction = c("Up", "Down", "Total"),
  Original_DEGs = c(850, 1375, 2225),
  Common_DEGs = c(
    length(common_up),
    length(common_down),
    length(common_up) + length(common_down)
  )
)

overlap_summary$Conserved_percent <- round(
  100 * overlap_summary$Common_DEGs /
    overlap_summary$Original_DEGs, 2
)

print(overlap_summary)

stopifnot(
  identical(rownames(res_MOR), rownames(res_TMM)),
  identical(rownames(res_MOR), rownames(res_UQ))
)

lfc_comparison <- data.frame(
  DESeq2 = res_MOR$log2FoldChange,
  TMM = res_TMM$log2FoldChange,
  Upper_quartile = res_UQ$log2FoldChange
)

cor(
  lfc_comparison,
  method = "pearson",
  use = "complete.obs"
)

library(ggplot2)

plot_df <- data.frame(
  Normalization = factor(
    rep(c("MOR", "TMM", "UQ"), each = 2),
    levels = c("MOR", "TMM", "UQ")
  ),
  Direction = factor(
    rep(c("Upregulated", "Downregulated"), 3),
    levels = c("Upregulated", "Downregulated")
  ),
  Number = c(
    DEG_comparison[1, "Up"],
    DEG_comparison[1, "Down"],
    DEG_comparison[2, "Up"],
    DEG_comparison[2, "Down"],
    DEG_comparison[3, "Up"],
    DEG_comparison[3, "Down"]
  )
)

p_A <- ggplot(
  plot_df,
  aes(x = Normalization, y = Number, fill = Direction)
) +
  geom_col(
    position = position_dodge(width = 0.75),
    width = 0.65
  ) +
  geom_text(
    aes(label = Number),
    position = position_dodge(width = 0.75),
    vjust = -0.5,
    size = 4
  ) +
  scale_fill_manual(values = c(
    "Upregulated" = "red3",
    "Downregulated" = "blue3"
  )) +
  scale_y_continuous(
    limits = c(0, 1600),
    expand = expansion(mult = c(0, 0.02))
  ) +
  labs(
    x = "Normalization method",
    y = "Number of DEGs",
    fill = NULL
  ) +
  theme_classic(base_size = 14) +
  theme(legend.position = "top")

print(p_A)

ggsave("Normalization_DEG_counts.pdf",
       p_A, width = 5, height = 4)

library(ggplot2)
library(ggVennDiagram)
library(patchwork)

#2. Panel B – DEG overlap
#B-1. Upregulated DEGs
names(up_sets) <- c("MOR", "TMM", "UQ")

p_B_up <- ggVennDiagram(
  up_sets,
  label = "count",
  label_alpha = 0,
  label_size = 5,
  set_size = 5,
  edge_size = 0.8
) +
  scale_fill_gradient(
    low = "white",
    high = "#D73027"
  ) +
  labs(title = "Upregulated DEGs") +
  theme_void(base_size = 14) +
  theme(
    legend.position = "none",
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 14
    )
  )

print(p_B_up)

ggsave(
  "Normalization_Venn_Up.pdf",
  p_B_up,
  width = 4.5,
  height = 4.5
)


#B-2. Downregulated DEGs
names(down_sets) <- c("MOR", "TMM", "UQ")

p_B_down <- ggVennDiagram(
  down_sets,
  label = "count",
  label_alpha = 0,
  label_size = 5,
  set_size = 5,
  edge_size = 0.8
) +
  scale_fill_gradient(
    low = "white",
    high = "#4575B4"
  ) +
  labs(title = "Downregulated DEGs") +
  theme_void(base_size = 14) +
  theme(
    legend.position = "none",
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 14
    )
  )

print(p_B_down)

ggsave(
  "Normalization_Venn_Down.pdf",
  p_B_down,
  width = 4.5,
  height = 4.5
)


p_B <- p_B_up | p_B_down

print(p_B)

ggsave(
  "Normalization_Panel_B_Venn.pdf",
  p_B,
  width = 9,
  height = 4.5
)

#3. Panel C – Log₂FC concordance
stopifnot(
  identical(rownames(res_MOR), rownames(res_TMM)),
  identical(rownames(res_MOR), rownames(res_UQ))
)

lfc_df <- data.frame(
  Geneid = rownames(res_MOR),
  MOR = res_MOR$log2FoldChange,
  TMM = res_TMM$log2FoldChange,
  UQ = res_UQ$log2FoldChange
)

# Retain genes with finite LFC values in all methods
lfc_df <- lfc_df[
  is.finite(lfc_df$MOR) &
    is.finite(lfc_df$TMM) &
    is.finite(lfc_df$UQ),
]

# Pearson correlation
r_TMM <- cor(
  lfc_df$MOR,
  lfc_df$TMM,
  method = "pearson"
)

r_UQ <- cor(
  lfc_df$MOR,
  lfc_df$UQ,
  method = "pearson"
)

# Identical and symmetric axis limits
axis_max <- ceiling(max(abs(
  unlist(lfc_df[, c("MOR", "TMM", "UQ")])
)))

axis_limits <- c(-axis_max, axis_max)

cat("Number of genes:", nrow(lfc_df), "\n")
cat("MOR vs TMM:", r_TMM, "\n")
cat("MOR vs UQ:", r_UQ, "\n")

#C-2. MOR vs. TMM

p_C_TMM <- ggplot(
  lfc_df,
  aes(x = MOR, y = TMM)
) +
  geom_point(
    color = "grey30",
    size = 0.6,
    alpha = 0.3
  ) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed",
    color = "red3",
    linewidth = 0.6
  ) +
  annotate(
    "text",
    x = -axis_max * 0.92,
    y = axis_max * 0.92,
    label = sprintf("Pearson r = %.6f", r_TMM),
    hjust = 0,
    vjust = 1,
    size = 4.5
  ) +
  coord_fixed(
    ratio = 1,
    xlim = axis_limits,
    ylim = axis_limits,
    expand = FALSE
  ) +
  labs(
    x = expression("MOR log"[2]*"FC"),
    y = expression("TMM log"[2]*"FC")
  ) +
  theme_classic(base_size = 14)

print(p_C_TMM)

ggsave(
  "Normalization_LFC_MOR_vs_TMM.pdf",
  p_C_TMM,
  width = 4.5,
  height = 4.5
)

#C-3. MOR vs. Upper-quartile
p_C_UQ <- ggplot(
  lfc_df,
  aes(x = MOR, y = UQ)
) +
  geom_point(
    color = "grey30",
    size = 0.6,
    alpha = 0.3
  ) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed",
    color = "red3",
    linewidth = 0.6
  ) +
  annotate(
    "text",
    x = -axis_max * 0.92,
    y = axis_max * 0.92,
    label = sprintf("Pearson r = %.6f", r_UQ),
    hjust = 0,
    vjust = 1,
    size = 4.5
  ) +
  coord_fixed(
    ratio = 1,
    xlim = axis_limits,
    ylim = axis_limits,
    expand = FALSE
  ) +
  labs(
    x = expression("MOR log"[2]*"FC"),
    y = expression("UQ log"[2]*"FC")
  ) +
  theme_classic(base_size = 14)

print(p_C_UQ)

ggsave(
  "Normalization_LFC_MOR_vs_UQ.pdf",
  p_C_UQ,
  width = 4.5,
  height = 4.5
)
