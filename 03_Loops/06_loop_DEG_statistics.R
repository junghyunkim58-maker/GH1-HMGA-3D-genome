library(ggplot2)
library(dplyr)

df <- data.frame(
  Category = c(
    "WT-specific","WT-specific",
    "Shared","Shared",
    "honQ-specific","honQ-specific"
  ),
  DEG = c("Up","Down","Up","Down","Up","Down"),
  Count = c(8,14, 65,145, 8,44),
  TotalGenes = c(244,244, 2576,2576, 445,445)
)

df <- df %>%
  mutate(
    Percent = Count / TotalGenes * 100,
    Category = factor(Category, levels=c("WT-specific","Shared","honQ-specific")),
    DEG = factor(DEG, levels=c("Up","Down"))
  )

p <- ggplot(df, aes(x=Category, y=Percent, fill=DEG)) +
  geom_col(position=position_dodge(width=0.75), width=0.65) +
  geom_text(
    aes(label=sprintf("%.1f%%", Percent)),
    position=position_dodge(width=0.75),
    vjust=-0.4,
    size=4
  ) +
  scale_fill_manual(values=c("Up"="#E64B35", "Down"="blue")) +
  labs(
    x="Reproducible loop cluster class",
    y="% of loop-associated genes"
  ) +
  ylim(0, 12) +
  theme_classic(base_size=14) +
  theme(
    axis.text.x=element_text(angle=30, hjust=1),
    legend.title=element_blank()
  )

ggsave("PanelB_reproducible_DEG_association.pdf", p, width=5.8, height=4)
ggsave("PanelB_reproducible_DEG_association.png", p, width=5.8, height=4, dpi=300)


# Down DEG enrichment: category A vs category B
fisher_down <- function(a_down, a_total, b_down, b_total, name){
  mat <- matrix(
    c(a_down, a_total - a_down,
      b_down, b_total - b_down),
    nrow=2,
    byrow=TRUE
  )
  test <- fisher.test(mat)
  data.frame(
    comparison=name,
    odds_ratio=as.numeric(test$estimate),
    p_value=test$p.value,
    conf_low=test$conf.int[1],
    conf_high=test$conf.int[2]
  )
}

stats_down <- bind_rows(
  fisher_down(44,445, 14,244, "honQ-specific vs WT-specific"),
  fisher_down(44,445, 145,2576, "honQ-specific vs Shared"),
  fisher_down(145,2576, 14,244, "Shared vs WT-specific")
)

write.table(stats_down,
            "Reproducible_downDEG_Fisher_stats.tsv",
            sep="\t", quote=FALSE, row.names=FALSE)

stats_down

stats_up <- bind_rows(
  fisher_down(8,445, 8,244, "honQ-specific vs WT-specific"),
  fisher_down(8,445, 65,2576, "honQ-specific vs Shared"),
  fisher_down(65,2576, 8,244, "Shared vs WT-specific")
)

write.table(stats_up,
            "Reproducible_upDEG_Fisher_stats.tsv",
            sep="\t", quote=FALSE, row.names=FALSE)
