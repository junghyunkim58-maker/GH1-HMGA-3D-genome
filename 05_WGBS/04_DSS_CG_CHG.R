library(data.table)
library(DSS)

base <- getwd()
setwd(base)

samples <- c("Col0_1","Col0_2","Col0_3","honQ_1","honQ_2","honQ_3")
group <- c(1,1,1,2,2,2)  # 1=Col0, 2=honQ

read_dss <- function(f){
  fread(f, col.names=c("chr","pos","N","X"))
}

run_ctx <- function(ctx, delta, pthresh=0.001, dis=200, minCG=3, minlen=50){
  message("==== Running DSS for ", ctx, " ====")
  
  files <- paste0(samples, "_", ctx, ".dss.tsv.gz")
  if (!all(file.exists(files))) {
    missing <- files[!file.exists(files)]
    stop("Missing files for ", ctx, ":\n", paste(missing, collapse="\n"))
  }
  
  dat_list <- lapply(files, read_dss)
  bs <- makeBSseqData(dat_list, sampleName=samples)
  
  dml <- DMLtest(bs, group1=which(group==1), group2=which(group==2))
  dmr <- callDMR(dml, p.threshold=pthresh, delta=delta, dis=dis, minCG=minCG, minlen=minlen)
  
  outdir <- file.path(base, "DSS_results")
  dir.create(outdir, showWarnings = FALSE)
  
  fwrite(as.data.table(dml),
         file.path(outdir, paste0("Col0_vs_honQ.", ctx, ".DML.tsv")),
         sep="\t")
  
  if (nrow(dmr) > 0) {
    bed <- as.data.table(dmr)
    bed[, start0 := start - 1L]     # BED 0-based
    bed[, length := end - start + 1L]
    
    bed_out <- bed[, .(
      chr,
      start = start0,
      end,
      length,
      nCG,
      meanMethy1,   # Col0
      meanMethy2,   # honQ
      diff.Methy,   # Col0 - honQ
      areaStat
    )]
    
    fwrite(bed_out,
           file.path(outdir, paste0("Col0_vs_honQ.", ctx, ".DMR.bed")),
           sep="\t", col.names=FALSE)
    
    fwrite(bed_out[diff.Methy < 0],
           file.path(outdir, paste0("Col0_vs_honQ.", ctx, ".hyper.DMR.bed")),
           sep="\t", col.names=FALSE)
    
    fwrite(bed_out[diff.Methy > 0],
           file.path(outdir, paste0("Col0_vs_honQ.", ctx, ".hypo.DMR.bed")),
           sep="\t", col.names=FALSE)
  } else {
    outdir <- file.path(base, "DSS_results")
    file.create(file.path(outdir, paste0("Col0_vs_honQ.", ctx, ".DMR.bed")))
    file.create(file.path(outdir, paste0("Col0_vs_honQ.", ctx, ".hyper.DMR.bed")))
    file.create(file.path(outdir, paste0("Col0_vs_honQ.", ctx, ".hypo.DMR.bed")))
    bed_out <- data.table()
  }
  
  list(ctx=ctx, dml=dml, dmr=dmr, bed=bed_out)
}
# Recorded CG and CHG settings. CHH omitted pending final parameter verification.
res_CG <- run_ctx("CG", delta=0.10, minCG=3)
res_CHG <- run_ctx("CHG", delta=0.10, minCG=3)
