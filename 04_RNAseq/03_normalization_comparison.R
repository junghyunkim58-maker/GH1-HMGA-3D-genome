# Reconstructed revision sensitivity analysis; compare with archived results.
suppressPackageStartupMessages({library(DESeq2); library(edgeR)})
raw <- read.delim('gene_counts.txt', comment.char='#', check.names=FALSE)
m <- as.matrix(raw[,7:ncol(raw)])
rownames(m) <- raw$Geneid
colnames(m) <- sub('\\.sorted\\.bam$', '', colnames(m))
samples <- c('Col0_1','Col0_2','honQ_1','honQ_2','honQ_3')
m <- m[,samples]; storage.mode(m) <- 'integer'
cd <- data.frame(genotype=factor(c('Col0','Col0','honQ','honQ','honQ'), levels=c('Col0','honQ')), row.names=samples)
base <- DESeqDataSetFromMatrix(m, cd, ~genotype)
base <- base[rowSums(counts(base)>=10)>=2,]
fit <- function(method) {
 d <- base
 if(method!='MOR') {
  y <- calcNormFactors(DGEList(counts=counts(d)), method=method)
  sf <- y$samples$lib.size*y$samples$norm.factors
  sizeFactors(d) <- sf/exp(mean(log(sf)))
 }
 d <- DESeq(d)
 r <- results(d, contrast=c('genotype','honQ','Col0'))
 r <- lfcShrink(d, coef='genotype_honQ_vs_Col0', res=r, type='normal')
 list(dds=d,res=r)
}
fits <- setNames(lapply(c('MOR','TMM','upperquartile'),fit),c('MOR','TMM','UQ'))
sets <- lapply(fits,function(f) {
 r <- as.data.frame(f$res); ok <- !is.na(r$padj)&r$padj<0.05
 list(up=rownames(r)[which(ok&r$log2FoldChange>=0.585)],down=rownames(r)[which(ok&r$log2FoldChange<=-0.585)])
})
tab <- do.call(rbind,lapply(names(sets),function(n) data.frame(method=n,up=length(sets[[n]]$up),down=length(sets[[n]]$down))))
tab$total <- tab$up+tab$down
print(tab)
write.table(tab,'DEG_comparison.tsv',sep='\t',row.names=FALSE,quote=FALSE)
common <- sapply(c('up','down'),function(k) length(Reduce(intersect,lapply(sets,`[[`,k))))
print(common)
lfc <- sapply(fits,function(f) f$res$log2FoldChange)
print(cor(lfc,use='pairwise.complete.obs'))
write.table(data.frame(gene=rownames(base),lfc),'LFC_comparison.tsv',sep='\t',row.names=FALSE,quote=FALSE)
saveRDS(list(fits=fits,sets=sets,common=common),'Normalization_results.rds')
writeLines(capture.output(sessionInfo()),'Normalization_sessionInfo.txt')
