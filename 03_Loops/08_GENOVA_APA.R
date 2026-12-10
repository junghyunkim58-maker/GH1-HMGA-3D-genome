# GENOVA APA; run from directory containing KR cool and six-column BEDPE files.
library(GENOVA)
library(reshape2)
library(ggplot2)
samples <- c("C1","C2","Q1","Q2")
dir.create("GENOVA_APA", showWarnings=FALSE)
read_loops <- function(file) {
  x <- read.table(file, header=FALSE)
  stopifnot(ncol(x)==6L)
  names(x) <- c("chr1","start1","end1","chr2","start2","end2")
  x
}
save_apa <- function(a, prefix) {
  saveRDS(a, paste0(prefix, ".rds"))
  q <- quantify(a)
  write.table(q$per_sample, paste0(prefix, "_quantification.tsv"), sep="\t", quote=FALSE)
  pdf(paste0(prefix, ".pdf"))
  print(visualise(a))
  dev.off()
}
for (kb in c(10,20)) {
  gi <- setNames(lapply(samples, function(s)
    load_contacts(sprintf("%s_%skb_KR.cool", s, kb), sample_name=s)), samples)
  # Sample-specific loop sets.
  for (s in samples) {
    loops <- read_loops(sprintf("%s_loops_%skb_highconf.tsv", s, kb))
    a <- APA(gi[s], bedpe=loops)
    save_apa(a, file.path("GENOVA_APA", sprintf("%s_%skb", s,kb)))
  }
  # Common reference: C2 loops, applied to all four matrices.
  gi_all <- c(WT=gi[c("C1","C2")], honQ=gi[c("Q1","Q2")])
  for (region in c("highconf","no_Peri","Peri_overlap")) {
    loops <- read_loops(sprintf("C2_loops_%skb_%s.tsv",kb,region))
    # Preserve original region-specific deduplication.
    if (region=="Peri_overlap" || (kb==20 && region=="no_Peri"))
      loops <- loops[!duplicated(loops),]
    a <- APA(explist=gi_all, bedpe=loops)
    prefix <- file.path("GENOVA_APA",sprintf("C2_reference_%skb_%s",kb,region))
    save_apa(a,prefix)
    # Original difference heatmaps: regional 10 kb and all 20 kb analyses.
    if (kb==10 && region=="highconf") next
    wt <- (a$signal[,,"WT.C1"]+a$signal[,,"WT.C2"])/2
    quad <- (a$signal[,,"honQ.Q1"]+a$signal[,,"honQ.Q2"])/2
    delta <- quad-wt
    stopifnot(all(dim(delta)==c(21L,21L)))
    coords <- seq(-10,10)*kb*1000
    dimnames(delta) <- list(as.character(coords),as.character(coords))
    write.table(delta,paste0(prefix,"_difference.tsv"),sep="\t",quote=FALSE)
    df <- melt(delta)
    names(df) <- c("x","y","value")
    df$x <- factor(df$x,levels=coords,labels=paste0(coords/1000," kb"))
    df$y <- factor(df$y,levels=coords,labels=paste0(coords/1000," kb"))
    g <- ggplot(df,aes(x,y,fill=value)) + geom_tile() +
      scale_fill_gradient2(low="blue",high="red",mid="white",midpoint=0,name="Difference") +
      labs(title="honQ - WT (APA difference)",x="Genomic distance",y="Genomic distance") +
      theme_minimal(base_size=12) +
      theme(axis.text.x=element_text(angle=45,hjust=1)) + coord_fixed()
    ggsave(paste0(prefix,"_difference.pdf"),g,width=7,height=7)
  }
}
writeLines(capture.output(sessionInfo()),"GENOVA_APA/sessionInfo.txt")
