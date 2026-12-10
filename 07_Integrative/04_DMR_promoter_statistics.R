library(ggplot2)

# -----------------------------
# -----------------------------
total_promoters <- 27655
all_DMR_promoters <- 2491
down_promoters <- 1356

down_allDMR <- 236   # <-- 여기 넣기

DMR_promoter <- c(
  CG  = 1355,
  CHG = 855,
  CHH = 1130
)

overlap <- c(
  CG  = 72,
  CHG = 66,
  CHH = 69
)

# -----------------------------
# -----------------------------
CG_percent  <- overlap["CG"]  / DMR_promoter["CG"]  * 100
CHG_percent <- overlap["CHG"] / DMR_promoter["CHG"] * 100
CHH_percent <- overlap["CHH"] / DMR_promoter["CHH"] * 100

nonDMR_total <- total_promoters - all_DMR_promoters
nonDMR_down  <- down_promoters - down_allDMR
nonDMR_percent <- nonDMR_down / nonDMR_total * 100

# -----------------------------
# -----------------------------
df <- data.frame(
  group = c("CG_DMR","CHG_DMR","CHH_DMR","non_DMR"),
  percent = c(CG_percent, CHG_percent, CHH_percent, nonDMR_percent)
)

# -----------------------------
# -----------------------------
get_p <- function(A, total_DMR){
  B <- total_DMR - A
  C <- nonDMR_down
  D <- nonDMR_total - C
  fisher.test(matrix(c(A,B,C,D), nrow=2, byrow=TRUE))$p.value
}

pvals <- c(
  get_p(overlap["CG"],  DMR_promoter["CG"]),
  get_p(overlap["CHG"], DMR_promoter["CHG"]),
  get_p(overlap["CHH"], DMR_promoter["CHH"])
)

p_label <- function(p){
  if(p < 0.001) return("***")
  if(p < 0.01)  return("**")
  if(p < 0.05)  return("*")
  return("ns")
}

labels <- sapply(pvals, p_label)

# -----------------------------
# -----------------------------
p <- ggplot(df, aes(x=group, y=percent, fill=group)) +
  
  geom_col(width=0.6, color="black") +
  
  scale_fill_manual(values=c(
    "CG_DMR"="#D6278B",
    "CHG_DMR"="#FF7F0E",
    "CHH_DMR"="#2CA02C",
    "non_DMR"="grey70"
  )) +
  
  ylab("% downregulated promoters") +
  xlab("") +
  
  theme_classic(base_size=14) +
  
  ggtitle("Enrichment of downregulated genes in DMR promoters") +
  
  annotate("text", x=1, y=df$percent[1]+0.5, label=labels[1]) +
  annotate("text", x=2, y=df$percent[2]+0.5, label=labels[2]) +
  annotate("text", x=3, y=df$percent[3]+0.5, label=labels[3])

p

ggsave("DMR_vs_nonDMR_enrichment.pdf", p, width=7, height=4)
