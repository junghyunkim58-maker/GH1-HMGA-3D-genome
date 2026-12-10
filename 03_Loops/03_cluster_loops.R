
library(dplyr)
library(readr)

tol <- 5000

loops <- read_tsv(
  "all_loops_5kb_with_sample.bedpe",
  col_names = c("chr1","start1","end1","chr2","start2","end2","score","sample"),
  show_col_types = FALSE
)

loops <- loops %>%
  mutate(
    center1 = floor((start1 + end1) / 2),
    center2 = floor((start2 + end2) / 2)
  ) %>%
  arrange(chr1, chr2, center1, center2)

clusters <- list()
cluster_id <- 0

for (i in seq_len(nrow(loops))) {
  row <- loops[i, ]
  assigned <- FALSE

  if (length(clusters) > 0) {
    for (j in seq_along(clusters)) {
      cl <- clusters[[j]]

      same_chr <- row$chr1 == cl$chr1[1] && row$chr2 == cl$chr2[1]
      close_anchor1 <- abs(row$center1 - mean(cl$center1)) <= tol
      close_anchor2 <- abs(row$center2 - mean(cl$center2)) <= tol

      if (same_chr && close_anchor1 && close_anchor2) {
        clusters[[j]] <- bind_rows(cl, row)
        assigned <- TRUE
        break
      }
    }
  }

  if (!assigned) {
    cluster_id <- cluster_id + 1
    clusters[[cluster_id]] <- row
  }
}

cluster_tables <- lapply(seq_along(clusters), function(i) {
  clusters[[i]] %>% mutate(cluster_id = paste0("loopCluster_", i))
})

clustered <- bind_rows(cluster_tables)

cluster_summary <- clustered %>%
  group_by(cluster_id, chr1, chr2) %>%
  summarise(
    start1 = round(mean(start1) / 5000) * 5000,
    end1   = start1 + 5000,
    start2 = round(mean(start2) / 5000) * 5000,
    end2   = start2 + 5000,
    present_C1 = as.integer(any(sample == "C1")),
    present_C2 = as.integer(any(sample == "C2")),
    present_Q1 = as.integer(any(sample == "Q1")),
    present_Q2 = as.integer(any(sample == "Q2")),
    n_loops_in_cluster = n(),
    samples = paste(sort(unique(sample)), collapse = ","),
    .groups = "drop"
  ) %>%
  select(cluster_id, chr1, start1, end1, chr2, start2, end2,
         present_C1, present_C2, present_Q1, present_Q2,
         n_loops_in_cluster, samples)

write_tsv(clustered, "loops_5kb_clustered_members.tsv")
write_tsv(cluster_summary, "loops_5kb_clustered_presence_tol5kb.tsv")
