# GENOVA relative contact probability; run from the matrix directory.
library(GENOVA)
library(dplyr)
library(ggplot2)
samples <- c("C1", "C2", "Q1", "Q2")
limits <- c(`1`=1000000, `5`=2000000, `10`=5000000, `20`=10000000)
colors <- c(C1="#F59EB5", C2="#D6278B", Q1="#64A7DB", Q2="#0000FF")
dir.create("GENOVA_RCP", showWarnings=FALSE)
for (kb in names(limits)) {
  gi <- setNames(lapply(samples, function(s)
    load_contacts(sprintf("%s_%skb_KR.cool", s, kb), sample_name=s)), samples)
  rcp <- RCP(explist=gi, chromsToUse=NULL, maxDistance=unname(limits[kb]))
  saveRDS(rcp, file.path("GENOVA_RCP", paste0("RCP_", kb, "kb.rds")))
  df <- rcp$smooth
  fit <- df %>% filter(distance > 0, P > 0) %>%
    mutate(log_dist=log10(distance), log_P=log10(P)) %>%
    group_by(samplename) %>%
    summarise(slope=coef(lm(log_P ~ log_dist))[2],
              intercept=coef(lm(log_P ~ log_dist))[1], .groups="drop")
  write.table(fit, file.path("GENOVA_RCP", paste0("slopes_", kb, "kb.tsv")),
              sep="\t", row.names=FALSE, quote=FALSE)
  g <- ggplot(df, aes(distance/1e6, P, color=samplename)) +
    geom_line(linewidth=1.2) + scale_color_manual(values=colors) +
    scale_x_log10(breaks=c(0.01,0.1,1,10)) + scale_y_log10() +
    labs(x="Genomic distance (Mb)", y="Contact probability", color=NULL) +
    theme_minimal(base_size=14)
  ggsave(file.path("GENOVA_RCP", paste0("RCP_", kb, "kb.pdf")), g, width=6, height=5)
  if (kb == "1") {
    local <- df %>% filter(distance > 0, distance < 10000) %>%
      mutate(log_dist=log10(distance), log_P=log10(P)) %>%
      group_by(samplename) %>%
      summarise(slope=coef(lm(log_P ~ log_dist))[2],
                intercept=coef(lm(log_P ~ log_dist))[1], .groups="drop")
    write.table(local, "GENOVA_RCP/local_slopes_1kb.tsv", sep="\t", row.names=FALSE, quote=FALSE)
  }
}
writeLines(capture.output(sessionInfo()), "GENOVA_RCP/sessionInfo.txt")
