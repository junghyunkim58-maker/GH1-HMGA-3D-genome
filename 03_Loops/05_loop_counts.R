# Revised Fig. 1H: individual replicates and means, no significance tests.
library(ggplot2)
df <- data.frame(Resolution=rep(c("10 kb","20 kb"),each=4), Sample=rep(c("C1","C2","Q1","Q2"),2), Genotype=rep(c("WT","WT","Quad","Quad"),2), LoopCount=c(339,411,560,635,121,152,182,214))
df$Genotype <- factor(df$Genotype, levels=c("WT","Quad"))
p <- ggplot(df,aes(Resolution,LoopCount,color=Genotype,group=Genotype)) + geom_point(position=position_dodge(.6),size=3.5) + stat_summary(fun=mean,geom="crossbar",position=position_dodge(.6),width=.4,linewidth=.6) + scale_color_manual(values=c(WT="#D95F8A",Quad="#1F78B4")) + scale_y_continuous(limits=c(0,800),breaks=seq(0,800,200)) + labs(x="Resolution",y="Number of loops") + theme_minimal(base_size=14) + theme(legend.position="top",axis.text=element_text(color="black"),axis.line=element_blank(),axis.ticks=element_blank(),panel.grid.major.x=element_blank(),panel.grid.minor=element_blank(),panel.grid.major.y=element_line(linetype="dashed",color="gray80",linewidth=.4))
ggsave("Fig1H_revised.pdf",p,width=4,height=4)
