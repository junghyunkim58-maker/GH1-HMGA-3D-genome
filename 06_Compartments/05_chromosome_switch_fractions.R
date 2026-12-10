library(dplyr)
library(readr)
library(tidyr)
library(ggplot2)

get_switch_df <- function(chr) {
  nodes <- read_csv(paste0(chr, "_nodes_with_comp.csv"), show_col_types = FALSE)
  tab <- prop.table(table(nodes$WT_comp, nodes$honQ_comp), 1)
  
  tibble(
    chr = paste0("Chr", chr),
    switch = c("A→B", "B→A"),
    frac = c(tab["A","B"], tab["B","A"])
  )
}

switch_df <- bind_rows(lapply(1:5, get_switch_df))

switch_df
ggplot(switch_df, aes(x = chr, y = frac, fill = switch)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6) +
  scale_fill_manual(
    values = c("A→B" = "#377EB8", "B→A" = "#E41A1C")
  ) +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = c(0, 0.25, 0.5, 0.75, 1)
  ) +
  labs(
    y = "Fraction of bins",
    x = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.title = element_blank(),
    axis.text.x = element_text(size = 11),
    axis.text.y = element_text(size = 11)
  )



ggplot(switch_df, aes(x = chr, y = frac, fill = switch)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6) +
  geom_text(
    aes(label = paste0(round(frac * 100, 1), "%")),
    position = position_dodge(width = 0.7),
    vjust = -0.3,
    size = 3.5
  ) +
  scale_fill_manual(
    values = c("A→B" = "#377EB8", "B→A" = "#E41A1C")
  ) +
  scale_y_continuous(
    limits = c(0, 1.05),   # ← 라벨 잘리지 않게 살짝 여유
    breaks = c(0, 0.25, 0.5, 0.75, 1)
  ) +
  labs(
    y = "Fraction of bins",
    x = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.title = element_blank(),
    axis.text.x = element_text(size = 11),
    axis.text.y = element_text(size = 11)
  )
