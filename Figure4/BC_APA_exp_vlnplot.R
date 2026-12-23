# Aim: Plot Vln plot of APA and Exp of Act(48h) vs Rest(0h)
# hint in: c07D-v3.R

# 1. load data ----
source("src/a0_source_data.R")
source("src/a1_view_vscode_in_browser.R")

# load fun when needed from my.functions.R and Tangbohu.Object.R


options(width=150)

outputRoot="output/pdf/"
keyword="fig4_"
# url: http://j3.biomooc.com:8000/file/dustbin/tmp/pipeline/output/pdf/fig4__B_DPAU_avg_per_cell.UMAP.pdf#toolbar=0

library(ggpubr)


# 2. avg DPAU of a cell ----
DPAU[1:4, 1:5]

# (1) all
colSums(is.na(DPAU)) |> hist(main="NA per cell", n=100)
abline(v=nrow(DPAU), lty=2, col="red")
table( colSums(is.na(DPAU))>= nrow(DPAU) ) #all NA
#FALSE
# 2968

# all
avgDPAUperCell = sapply( colnames(DPAU), function(x){
  mean(DPAU[,x], na.rm = T)
})
is.na(avgDPAUperCell) |> table()
avgDPAUperCell[is.na(avgDPAUperCell)] #0
#order
cids=paste0(sub("_\\d$", "_", colnames(scObj)), scObj@meta.data$orig.ident);
str(cids) #chr [1:2968] "AAACACCA_0hRep1" "AAACGAGA_0hRep1" "AACAGTGT_0hRep1"
avgDPAUperCell=avgDPAUperCell[cids]
scObj@meta.data$meanDPAU=as.numeric(avgDPAUperCell)


# (2)2 types of APA
#1)
avgDPAUperCell.tandem = sapply( colnames(DPAU), function(x){
    mean(DPAU[genes.tandem,x], na.rm = T)
})
scObj@meta.data$meanDPAUyes=as.numeric(avgDPAUperCell.tandem)
#2)
avgDPAUperCell.exonSwitch = sapply( colnames(DPAU), function(x){
    mean(DPAU[genes.exonSwitch,x], na.rm = T)
})
scObj@meta.data$meanDPAUno=as.numeric(avgDPAUperCell.exonSwitch)

#
DimPlot(scObj, label=T)
FeaturePlot(scObj, features = c("meanDPAU", "meanDPAUyes", "meanDPAUno"), 
            cols = c("navy", 'red'))


# (3) get more info column
tmp = FetchData(scObj, vars = c("PC_1", "PC_2", "PC_3",
                                 "UMAP_1", "UMAP_2", 
                                 "orig.ident", "time", "seurat_clusters", #"Phase",
                                 "cid", "seurat_cid",
                                 "meanDPAU", "meanDPAUyes", "meanDPAUno"))

#tmp$cid=paste0(sub("_\\d$", "_", rownames(tmp)),  tmp$orig.ident)
#tmp$cidRNA=rownames(tmp) #table(tmp$seurat_cid == tmp$cidRNA)
rownames(tmp)=tmp$cid
head(tmp)
#> head(tmp, 2)
#                     PC_1     PC_2       PC_3    UMAP_1    UMAP_2 orig.ident time seurat_clusters             cid seurat_cid  meanDPAU meanDPAUyes
#AAACACCA_0hRep1 -8.673561 3.247631 -0.6362789 -5.184605 -4.673877     0hRep1   0h               7 AAACACCA_0hRep1 AAACACCA_1 0.6205776   0.7100340
#AAACGAGA_0hRep1 -9.510721 3.157092 -1.8903984 -5.264339 -4.197938     0hRep1   0h               7 AAACGAGA_0hRep1 AAACGAGA_1 0.6454979   0.7234144
#                meanDPAUno
#AAACACCA_0hRep1  0.6081960
#AAACGAGA_0hRep1  0.6480455

write.table(tmp, paste0(outputRoot,keyword, "__DPAU_avg_per_cell.time.violin.df.txt"))




# 3. plot DPAU ----

# (1)plot mean DAPU per cell on UMAP
library(ggplot2)
# on UMAP
p1=ggplot((function(){
  t1=tmp
  t1[which(t1$meanDPAU<0.5), ]$meanDPAU=0.5
  t1
})(), aes(UMAP_1, UMAP_2, color=meanDPAU)) + 
  geom_point(size=0.3)+
  theme_classic()+
  scale_color_gradient2(name="DPAU",low = "navyblue",  mid="grey90",  high = "firebrick3", midpoint = 0.68)+
  ggtitle( paste0("all 2pA genes") )
p1
#
p2=ggplot((function(){
  t1=tmp
  t1[which(t1$meanDPAUyes<0.5), ]$meanDPAUyes=0.5
  t1
})(), aes(UMAP_1, UMAP_2, color=meanDPAUyes)) + 
  geom_point(size=0.3)+
  theme_classic()+
  scale_color_gradient2(name="DPAU",low = "navyblue",  mid="grey90",  high = "firebrick3", midpoint = 0.68)+
  ggtitle( paste0("Tandem") )
p2
#
p3=ggplot((function(){
  t1=tmp
  t1[which(t1$meanDPAUno<0.5), ]$meanDPAUno=0.5
  t1
})(), aes(UMAP_1, UMAP_2, color=meanDPAUno)) + 
  geom_point(size=0.3)+
  theme_classic()+
  scale_color_gradient2(name="DPAU",low = "navyblue",  mid="grey90",  high = "firebrick3", midpoint = 0.68)+
  ggtitle( paste0("Exon Switch") )
p3
#
pdf( paste0(outputRoot, keyword, '_GH_DPAU_avg_per_cell.UMAP.pdf'), width=2.8, height=2.4)
print(p1)
print(p2)
print(p3)
dev.off()




# (2) plot DPAU group by cluster
# violin plot, by cluster
levels(tmp$seurat_clusters)
#
pA1=ggplot(tmp, aes(x=seurat_clusters, y=meanDPAU, fill=seurat_clusters))+
  geom_violin(scale="width", color="#00112200")+
  geom_boxplot(width=0.2, fill="white", outlier.shape = NA)+
  theme_classic(base_size = 12)+
  coord_flip()+
  theme(
    text = element_text(size = 12),
    axis.text.x=element_text(angle=30, hjust=1),
    legend.position = "none",
  )+
  labs(x="Cell cluster", y="Average DPAU", title="All 2pA genes")+
  #ylim(0.3, 0.85)+
  ylim(0, 1)+
  #scale_fill_manual(values= c(hue_pal()(12)) )
  scale_fill_manual(values= colorset.cluster )
pA1
#
pA2=ggplot(tmp, aes(x=seurat_clusters, y=meanDPAUyes, fill=seurat_clusters))+
  geom_violin(scale="width", color="#00112200")+
  geom_boxplot(width=0.2, fill="white", outlier.shape = NA)+
  theme_classic(base_size = 12)+
  coord_flip()+
  theme(
    text = element_text(size = 12),
    axis.text.x=element_text(angle=30, hjust=1),
    legend.position = "none",
  )+
  labs(x="Cell cluster", y="Average DPAU", title="tandem")+
  #ylim(0.3, 0.85)+
  ylim(0, 1)+
  scale_fill_manual(values= colorset.cluster )
pA2
#
pA3=ggplot(tmp, aes(x=seurat_clusters, y=meanDPAUno, fill=seurat_clusters))+
  geom_violin(scale="width", color="#00112200")+
  geom_boxplot(width=0.2, fill="white", outlier.shape = NA)+
  theme_classic(base_size = 12)+
  coord_flip()+
  theme(
    text = element_text(size = 12),
    axis.text.x=element_text(angle=30, hjust=1),
    legend.position = "none",
  )+
  labs(x="Cell cluster", y="Average DPAU", title="exon switch")+
  #ylim(0.3, 0.85)+
  ylim(0, 1)+
  scale_fill_manual(values= colorset.cluster )
pA3

pdf(paste0(outputRoot, keyword, "_DEF_DPAU_distribution_avg_per_cell.cellCluster.violin.pdf"),
       width=2.6, height=2.3)
print(pA1)
print(pA2)
print(pA3)
dev.off()



## (3) by time ====
pB1=ggplot(tmp, aes(x=time, y=meanDPAU, fill=time))+
  geom_violin( scale="width", color="#00112200")+
  geom_boxplot(width=0.1, fill="white", outlier.shape = NA)+
  theme_classic(base_size = 12)+
  coord_flip()+
  theme(
    axis.text.x=element_text(angle=30, hjust=1),
    legend.position = "none",
    strip.background = element_rect(color="#00112200"), #strip border
    panel.background = element_rect( color="black", linetype = 1, size=rel(2) ),
  )+
  labs(x="Activation time", y="Average DPAU per cell", title="All 2pA genes")+
  #ylim(0.40, 0.82)+
  ylim(0, 1)+
  scale_fill_manual(values= colorset.time)
pB1
#
pB2=ggplot(tmp, aes(x=time, y=meanDPAUyes, fill=time))+
  geom_violin( scale="width", color="#00112200")+
  #geom_boxplot(width=0.1, fill="white", outlier.size = 0.1)+
  geom_boxplot(width=0.1, fill="white", outlier.shape = NA)+
  theme_classic(base_size = 12)+
  coord_flip()+
  theme(
    axis.text.x=element_text(angle=30, hjust=1),
    legend.position = "none",
    strip.background = element_rect(color="#00112200"), #strip border
    panel.background = element_rect( color="black", linetype = 1, size=rel(2) ),
  )+
  labs(x="Activation time", y="Average DPAU per cell", title="tandem")+
  ylim(0, 1)+
  scale_fill_manual(values= colorset.time)
pB2
#
pB3=ggplot(tmp, aes(x=time, y=meanDPAUno, fill=time))+
  geom_violin( scale="width", color="#00112200")+
  geom_boxplot(width=0.1, fill="white", outlier.shape = NA)+
  theme_classic(base_size = 12)+
  coord_flip()+
  theme(
    axis.text.x=element_text(angle=30, hjust=1),
    legend.position = "none",
    strip.background = element_rect(color="#00112200"), #strip border
    panel.background = element_rect( color="black", linetype = 1, size=rel(2) ),
  )+
  labs(x="Activation time", y="Average DPAU per cell", title="exon switch")+
  ylim(0, 1)+
  scale_fill_manual(values= colorset.time)
pB3
#
pdf(paste0(outputRoot,keyword, "_1_DPAU_avg_per_cell.time.violin.pdf"),
       width=4.3, height=2)
print(pB1)
print(pB2)
print(pB3)
dev.off()
#



## (4) vertical version: 0h, 18h ====
tmpB=tmp[which(tmp$time!="18h"),]
tmpB$time=factor(tmpB$time, levels=c("0h", "48h"))
#
colorset.time2=c("0h"="#FFA500", "48h"="#FF1493");
#
pC1=ggplot(tmpB, aes(x=time, y=meanDPAUyes, fill=time))+
  geom_violin( scale="width", color="#00112200")+
  geom_boxplot(width=0.1, fill="white", outlier.shape = NA)+
  theme_classic(base_size = 12)+
  #coord_flip()+
  theme(
    axis.text.x=element_text(angle=30, hjust=1, size=11),
    axis.text.y = element_text(size = 11),
    legend.position = "none",
    strip.background = element_rect(color="#00112200"), #strip border
    panel.background = element_rect( color="black", linetype = 1, size=rel(2) ),
  )+
  labs(x="Activation time", y="Average DPAU per cell", title="Tandem")+
  #ylim(0.40, 0.82)+
  ylim(0, 1.12)+
  scale_fill_manual(values= colorset.time2)+
  stat_compare_means(
    comparisons = list(c("0h", "48h")),
    method = "wilcox.test",
    #label = "p.signif"
    label = "p.format"
  );pC1
#
pC2=ggplot(tmpB, aes(x=time, y=meanDPAUno, fill=time))+
  geom_violin( scale="width", color="#00112200")+
  geom_boxplot(width=0.1, fill="white", outlier.shape = NA)+
  theme_classic(base_size = 12)+
  #coord_flip()+
  theme(
    axis.text.x=element_text(angle=30, hjust=1, size=11),
    axis.text.y = element_text(size = 11),
    legend.position = "none",
    strip.background = element_rect(color="#00112200"), #strip border
    panel.background = element_rect( color="black", linetype = 1, size=rel(2) ),
  )+
  labs(x="Activation time", y="Average DPAU per cell", title="Exon Switch")+
  #ylim(0.40, 0.82)+
  ylim(0, 1.12)+
  scale_fill_manual(values= colorset.time2)+
  stat_compare_means(
    comparisons = list(c("0h", "48h")),
    method = "wilcox.test",
    #label = "p.signif"
    label = "p.format"
  );pC2
#
pdf(paste0(outputRoot,keyword, "_B2_DPAU_avg_per_cell.time_Vertical.violin.pdf"),
       width=3.5, height=2.7)
print(pC1+pC2)
dev.off()






# 4. plot exp vlnplot ----
mat <- GetAssayData(scObj, slot = "data")  # log-normalized
score_tandem <- colMeans(mat[intersect(rownames(mat), genes.tandem), ])
score_exonSwitch <- colMeans(mat[intersect(rownames(mat), genes.exonSwitch), ])
exp_df=data.frame(
  cid=names(score_tandem),
  tandem=score_tandem |> as.numeric(),
  exonSwitch=score_exonSwitch |> as.numeric(),
  row.names = 1
)
# add time
cellInfo |> head(2)
exp_df$time=scObj@meta.data$time[match(rownames(exp_df), scObj@meta.data$seurat_cid)]
table(exp_df$time)
# 0h  18h  48h 
# 718 1117 1133
head(exp_df, 2)
#              tandem exonSwitch time
#AAACACCA_1 0.1675638  0.1353640   0h
#AAACGAGA_1 0.1836722  0.1321289   0h

# save
write.table(exp_df, paste0(outputRoot,keyword, "_C_exp_avg_per_cell.time_Vertical.violin.df.txt"))

# plot
# vertical version: 0h, 18h, expression level
tmpC=exp_df[which(exp_df$time!="18h"),]
tmpC$time=factor(tmpC$time, levels=c("0h", "48h"))
#
colorset.time2=c("0h"="#FFA500", "48h"="#FF1493");
#
pD1=ggplot(tmpC, aes(x=time, y=tandem, fill=time))+
  geom_violin( scale="width", color="#00112200")+
  geom_boxplot(width=0.1, fill="white", outlier.size = 0.1)+
  theme_classic(base_size = 12)+
  #coord_flip()+
  theme(
    axis.text.x=element_text(angle=30, hjust=1, size=11),
    axis.text.y = element_text(size = 11),
    legend.position = "none",
    strip.background = element_rect(color="#00112200"), #strip border
    panel.background = element_rect( color="black", linetype = 1, size=rel(2) ),
  )+
  labs(x="Activation time", y="Average exp per cell", title="Tandem")+
  ylim(0, 0.46)+
  scale_fill_manual(values= colorset.time2)+
  stat_compare_means(
    comparisons = list(c("0h", "48h")),
    method = "wilcox.test",
    #label = "p.signif"
    label = "p.format"
  );pD1
#
pD2=ggplot(tmpC, aes(x=time, y=exonSwitch, fill=time))+
  geom_violin( scale="width", color="#00112200")+
  geom_boxplot(width=0.1, fill="white", outlier.size = 0.1)+
  theme_classic(base_size = 12)+
  #coord_flip()+
  theme(
    axis.text.x=element_text(angle=30, hjust=1, size=11),
    axis.text.y = element_text(size = 11),
    legend.position = "none",
    strip.background = element_rect(color="#00112200"), #strip border
    panel.background = element_rect( color="black", linetype = 1, size=rel(2) ),
  )+
  labs(x="Activation time", y="Average exp per cell", title="Exon switch")+
  ylim(0, 0.46)+
  scale_fill_manual(values= colorset.time2)+
  stat_compare_means(
    comparisons = list(c("0h", "48h")),
    method = "wilcox.test",
    label = "p.format"
  );pD2
#
pdf(paste0(outputRoot,keyword, "_C_exp_avg_per_cell.time_Vertical.violin.pdf"),
       width=3.5, height=2.7)
print(pD1+pD2)
dev.off()

