library(tidyverse)

atac1 <- read.delim(
  "ATAC_GSE270450_boundary_quantification.tab",
  header = FALSE, skip = 1
)

colnames(atac1) <- c(
  "chr", "start", "end", "WT_rep1", "WT_rep2"
)

atac2 <- read.delim(
  "ATAC_GSE287841_boundary_quantification.tab",
  header = FALSE, skip = 1
)

colnames(atac2) <- c(
  "chr", "start", "end", "WT_ATAC"
)

bound <- read.delim(
  "WT_HMG2_bound_boundaries_chr_nuclear.bed",
  header = FALSE
)

unbound <- read.delim(
  "WT_HMG2_unbound_boundaries_chr_nuclear.bed",
  header = FALSE
)

colnames(bound) <- c("chr", "start", "end")
colnames(unbound) <- c("chr", "start", "end")

bound$Group <- "HMG2-bound"
unbound$Group <- "HMG2-unbound"

boundaries <- bind_rows(bound, unbound)

table(boundaries$Group)


atac1$chr <- tolower(atac1$chr)
atac2$chr <- tolower(atac2$chr)

df <- boundaries %>%
  inner_join(atac1, by = c("chr", "start", "end")) %>%
  inner_join(atac2, by = c("chr", "start", "end"))

df$Group <- factor(
  df$Group,
  levels = c("HMG2-bound", "HMG2-unbound")
)

dim(df)
table(df$Group)
head(df)
colSums(is.na(df))




summary_ATAC <- df %>%
  group_by(Group) %>%
  summarise(
    n = n(),
    Rep1_mean = mean(WT_rep1),
    Rep1_median = median(WT_rep1),
    Rep2_mean = mean(WT_rep2),
    Rep2_median = median(WT_rep2),
    GSE287841_mean = mean(WT_ATAC),
    GSE287841_median = median(WT_ATAC)
  )

print(summary_ATAC, width = Inf)


df_long <- df %>%
  pivot_longer(
    cols = c(WT_rep1, WT_rep2, WT_ATAC),
    names_to = "Sample",
    values_to = "ATAC_signal"
  )

df_long$Sample <- factor(
  df_long$Sample,
  levels = c("WT_rep1", "WT_rep2", "WT_ATAC"),
  labels = c(
    "GSE270450 (Rep1)",
    "GSE270450 (Rep2)",
    "GSE287841"
  )
)

p <- ggplot(
  df_long,
  aes(x = Group, y = ATAC_signal, fill = Group)
) +
  geom_boxplot(
    width = 0.6,
    outlier.shape = NA
  ) +
  facet_wrap(~Sample, scales = "free_y", nrow = 1) +
  scale_fill_manual(
    values = c(
      "HMG2-bound" = "#D73027",
      "HMG2-unbound" = "#4575B4"
    )
  ) +
  labs(
    x = NULL,
    y = "Mean ATAC-seq signal"
  ) +
  theme_classic(base_size = 14) +
  theme(
    legend.position = "none",
    strip.background = element_blank(),
    strip.text = element_text(face = "bold"),
    axis.text.x = element_text(
      angle = 30, hjust = 1, color = "black"
    ),
    axis.text.y = element_text(color = "black")
  )

print(p)


  ggsave(
    "ATAC_boundary_boxplot.pdf",
    plot = p,
    width = 9,
    height = 4.5
  )
#correction
p_log <- p +
  aes(y = log2(ATAC_signal + 1)) +
  labs(y = "log2(mean ATAC-seq signal + 1)")

print(p_log)


stat_ATAC <- df_long %>%
  group_by(Sample) %>%
  summarise(
    n_bound = sum(Group == "HMG2-bound"),
    n_unbound = sum(Group == "HMG2-unbound"),
    mean_bound = mean(ATAC_signal[Group == "HMG2-bound"]),
    mean_unbound = mean(ATAC_signal[Group == "HMG2-unbound"]),
    median_bound = median(ATAC_signal[Group == "HMG2-bound"]),
    median_unbound = median(ATAC_signal[Group == "HMG2-unbound"]),
    mean_reduction = 100 * (1 - mean_bound / mean_unbound),
    median_reduction = 100 * (1 - median_bound / median_unbound),
    p_value = wilcox.test(
      ATAC_signal ~ Group,
      exact = FALSE
    )$p.value
  ) %>%
  ungroup() %>%
  mutate(
    p_adjusted = p.adjust(p_value, method = "BH")
  )

print(stat_ATAC, width = Inf)

stat_label <- df_long %>%
  group_by(Sample) %>%
  summarise(
    y = max(log2(ATAC_signal + 1)) + 0.5
  )

p_final <- p_log +
  geom_segment(
    data = stat_label,
    aes(x = 1, xend = 2, y = y, yend = y),
    inherit.aes = FALSE
  ) +
  geom_text(
    data = stat_label,
    aes(x = 1.5, y = y + 0.3, label = "****"),
    inherit.aes = FALSE,
    size = 6
  ) +
  scale_y_continuous(
    expand = expansion(mult = c(0.05, 0.12))
  )

print(p_final)


  ggsave(
    "ATAC_boundary_boxplot_final.pdf",
    plot = p_final,
    width = 9,
    height = 4.5
  )

write.table(
  stat_ATAC,
  "ATAC_boundary_statistics.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
