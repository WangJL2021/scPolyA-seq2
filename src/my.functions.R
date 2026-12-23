# 保持谨慎!
library(ggplot2)

# install pkgs====
if(0){
#BiocManager::install("celldex")
#BiocManager::install("SingleR")
library(celldex)
ls("package:celldex")

# select one
#options(BioC_mirror="https://mirrors.tuna.tsinghua.edu.cn/bioconductor")
options(BioC_mirror="https://mirrors.westlake.edu.cn/bioconductor/")

# select one
#options("repos" = c(CRAN="https://mirrors.tuna.tsinghua.edu.cn/CRAN/"))
options("repos" = c(CRAN="https://mirrors.westlake.edu.cn/CRAN/"))



# install.packages("biomaRt") #failed

# install.packages("networkD3")
# install.packages("webshot")
# install.packages("ggalluvial")
# install.packages("Seurat") #V5
# install.packages("factoextra")
# install.packages('NMF')
# install.packages("CCA") #1.2.2
# install.packages("ggpubr") #0.6.0
# install.packages("vegan") #2.6-6.1

install.packages("nscancor") #0.7.0.6
install.packages("PMA") #1.2.3
install.packages("nscancor") #0.7.0.6
install.packages("ggpointdensity") #0.1.0

packageVersion("nscancor")



## ClusterGVis
# BiocManager::install("ggtree")
# object 'warning_wrap' not found
remotes::install_github('YuLab-SMU/ggtree')
BiocManager::install("clusterProfiler")

install.packages("mycor")

# sudo apt install libmagick++-dev
install.packages("magick")


#install.packages("tcltk") #base cant update
BiocManager::install("widgetTools")
BiocManager::install("Mfuzz")

# Mfuzz

devtools::install_github("junjunlab/ClusterGVis") #in shell R
#sjlabelled, datawizard, insight, uuid, sjmisc, ppcor, mycor, ggiraph, magick, ggiraphExtra
# ERROR: dependencies ‘clusterProfiler’, ‘jjAnno’, ‘Mfuzz’, ‘org.Mm.eg.db’, ‘WGCNA’ are not available for package ‘ClusterGVis’


# 
install.packages("SYNCSA")
}




# colorset ----

# low, high
colorset.low_high=c("#3953a4", "#ed2024")

# gene cluster 3
colors.cluster = c('#E64B35','#4DBBD5','#3C5488')


# 4 sample: 2 pairs
# colorset: AML025
colorset.AML = c(AML027="#F8766D", AML035="#FF0000", ctrl1="#A4DDDF", ctrl2="#00BFC4") #light before, dark after
barplot( rep(1,4), col = colorset.AML )


# 3 time points, 8 samples
colorset.sample=c( "orange", "orange4",
                   # "hotpink","deeppink", "red",  
                   "cadetblue3","royalblue1", "navy",
                   "#ff9999", "deeppink", "#9F0429"
                   )
# to hex colors
colorset.sample=c( "#FFA500", "#8B5A00", #0h
                "#7AC5CD","#4876FF", "#000080", #18h
                "#ff9999", "#FF1493", "#9F0429" #48h
                )


# 3 time points;
colorset.time=c("0h"="#FFA500", "18h"="#4876FF", "48h"="#FF1493");
# scale_color_manual(values=c("#FFA500", "#FF1493", "#4876FF") ) #for 0h, 18h ,48h
colour=c("#DC143C","#0000FF","#20B2AA","#FFA500","#9370DB","#98FB98","#F08080","#1E90FF","#7CFC00","#FFFF00",  
         "#808000","#FF00FF","#FA8072","#7B68EE","#9400D3","#800080","#A0522D","#D2B48C","#D2691E","#87CEEB","#40E0D0","#5F9EA0",
         "#FF1493","#0000CD","#008B8B","#FFE4B5","#8A2BE2","#228B22","#E9967A","#4682B4","#32CD32","#F0E68C","#FFFFE0","#EE82EE",
         "#FF6347","#6A5ACD","#9932CC","#8B008B","#8B4513","#DEB887")
barplot( rep(1, length(colour)), col = colour, border = NA, space = 0)


colorset.genetypes=c("#aaaaaa","#E64B35", "#4DBBD5") #One_pA->Consistent pA, Tandem APA, Exon_switch APA
scales::show_col(colorset.genetypes)


# 9 clusters
library(scales)
color.set1=scales::hue_pal()(9); color.set1
# "#F8766D" "#D39200" "#93AA00" "#00BA38" "#00C19F" "#00B9E3" "#619CFF" "#DB72FB" "#FF61C3"
barplot( rep(1, length(color.set1)), col = color.set1, border = NA, space = 0, yaxt="n")


# cluster 0:11
#colorset.cluster = c(ggsci::pal_npg()(10), "#F2AF1C", "#668C13" ); colorset.cluster
#t1=ggsci::pal_npg()(10); t1
#sapply(t1, function(x){substr(x, 1, 7)}) |> as.character() |> jsonlite::toJSON() #remove FF at the end
#colorset.cluster = c("#E64B35","#4DBBD5","#00A087","#3C5488","#F39B7F","#8491B4",
#                     "#91D1C2","#DC0000","#7E6148","#B09C85", "#F2AF1C", "#668C13" ); colorset.cluster
#"#E64B35FF" "#4DBBD5FF" "#00A087FF" "#3C5488FF" "#F39B7FFF" "#8491B4FF" "#91D1C2FF" "#DC0000FF" "#7E6148FF" "#B09C85FF"
colorset.cluster = c("#E64B35","#4DBBD5","#DC0000", "#3C5488","#F39B7F","#8491B4",
                     "#91D1C2","#00A087","#7E6148","#B09C85", "#F2AF1C", "#668C13" ); colorset.cluster
barplot( rep(1, length(colorset.cluster)), col = colorset.cluster, border = NA, space = 0, yaxt="n")


# Rest, Act color
colorset.status=c("navy", "red3")

# 2 APA types
colorset.apatype=c("#C83279", "#0182D5") #exonSwitch,tandem
colorset.apatypes=c("#7e1414", "#14156e", "black") #
 #scale_color_manual(values = c("Early/sustained changes" = "#7e1414",
 #                               "Early/transient changes" = "#14156e",
 #                               "Late changes"="black"))

# G1, S, G2M
colorset.cycle=c(G1="#3AC96D", S="#FDE725", G2M='deeppink')
barplot( rep(1,3), col = colorset.cycle )
# scale_color_manual(breaks = c("G1", "S", "G2M"), values=colorset.cycle)

# 3 color dot plot 
barplot( rep(1,3), col = c("#FDE725", "#3AC96D", "#440154") )


# 6 cell cycles5
library(RColorBrewer)
colorset.cycle5 = RColorBrewer::brewer.pal(n = 6,name = "Set2")[1:5]
names(colorset.cycle5)=c('G1S',"S","G2M","M","MG1")
colorset.cycle5


# 7.motif
# scripts_PBMC/c07D_2pAgenes_DPAU_gDPAU-V3.R:1151:colorset.motif <- c(

# motif 的颜色组合
colorset.motif <- c(
  "#D9D9D9",
  "#3569A8", # AATAAA  蓝
  "#6BAED6", # ATTAAA  浅蓝，与 AATAAA 接近
  "#E69F00", # AGTAAA  橙
  "#009E73", # TATAAA  蓝绿色
  "#CC79A7", # ACTAAA  粉紫
  "#8C564B", # AATATA  棕
  "#7B61A8", # CATAAA  紫
  "#D55E00", # AATACA  朱红
  "#4E8B3D", # AAGAAA  绿
  "#A6761D", # AATGAA  土黄
  "#56B4E9", # TTTAAA  天蓝
  "#B24745", # TTAAAG  暗红
  "#00A6A6", # AATAAT  青
  "#E377C2", # GATAAA  亮粉
  "#6C8E3D", # AAACAT  橄榄绿
  "#9467BD", # TTAAAT  紫罗兰
  "#F28E2B", # AACAAG  橙黄
  "#3B6FB6", # AATAGA  蓝
  "#8C8C8C", # AACAAA  灰
  "#B5A642", # AATAAC  黄绿
  "#C44E52", # ATTATA  红
  "#2A9D8F", # ATTACA  青绿
  "#8172B3" # AATAAG  淡紫
  #"#A05A2C"  # 预留位置
)

motif.list=c(
"AATAAA", "ATTAAA", "AGTAAA", "TATAAA", "ACTAAA", "AATATA", "CATAAA", "AATACA", "AAGAAA",
"AATGAA", "TTTAAA", "TTAAAG", "AATAAT", "GATAAA", "AAACAT", "TTAAAT",
"AACAAG", "AATAGA", "AACAAA", "AATAAC", "ATTATA", "ATTACA", "AATAAG")
names(colorset.motif)=c("", motif.list)
colorset.motif
colorset.motif[c("AATAAA")]




# 这个 color bar 来自于monocle，画热图效果很好。该渐变色原理和细节请参考 http://www.biomooc.com/R/R-color.html#2_3
# fn1
table.ramp = function (n, mid = 0.5, sill = 0.5, base = 1, height = 1) {
  x <- seq(0, 1, length.out = n)
  y <- rep(0, length(x))
  sill.min <- max(c(1, round((n - 1) * (mid - sill/2)) + 1))
  sill.max <- min(c(n, round((n - 1) * (mid + sill/2)) + 1))
  y[sill.min:sill.max] <- 1
  base.min <- round((n - 1) * (mid - base/2)) + 1
  base.max <- round((n - 1) * (mid + base/2)) + 1
  xi <- base.min:sill.min
  yi <- seq(0, 1, length.out = length(xi))
  i <- which(xi > 0 & xi <= n)
  y[xi[i]] <- yi[i]
  xi <- sill.max:base.max
  yi <- seq(1, 0, length.out = length(xi))
  i <- which(xi > 0 & xi <= n)
  y[xi[i]] <- yi[i]
  height * y
}

# fn2
rgb.tables=function (n, red = c(0.75, 0.25, 1), green = c(0.5, 0.25, 1),  blue = c(0.25, 0.25, 1)) {
  rr <- do.call("table.ramp", as.list(c(n, red)))
  gr <- do.call("table.ramp", as.list(c(n, green)))
  br <- do.call("table.ramp", as.list(c(n, blue)))
  rgb(rr, gr, br)
}

# fn3
blue2green2red=function (n) {
  rgb.tables(n, red = c(0.8, 0.2, 1), green = c(0.5, 0.4, 0.8), blue = c(0.2, 0.2, 1))
}

if(0){
  bks <- seq(-3.1,3.1, by = 0.1)
  hmcols <- blue2green2red(length(bks) - 1)
  hmcols
}





#' show colorlist using R base barplot
#'
#' @param colorset color array
#' @param title main title, or sub title
#' @param hex.show whether print color names out
#' @param angle text rotation
#'
#' @return
#' @export
#'
#' @examples
showColorlist=function(colorset, hex.show=T, title="", angle=60){
  #colorset.cluster = c(ggsci::pal_npg()(10), "#F2AF1C", "#668C13" ); colorset.cluster
  #"#E64B35FF" "#4DBBD5FF" "#00A087FF" "#3C5488FF" "#F39B7FFF" "#8491B4FF" "#91D1C2FF" "#DC0000FF" "#7E6148FF" "#B09C85FF"
  oldPar=par(no.readonly = T)
  #par(mar = c(0, 0, 5.5, 1.5)) #bottom, left, top, right
  
  # 凑参数列表
  my_params = list(
    height=rep(1, length(colorset)), 
    col = colorset, 
    border = NA, space = 0, yaxt="n"
  )
  if(T==hex.show){
    my_params$sub=title
  }else{
    my_params$main=title
  }
  #执行绘图函数
  posX=do.call(barplot, my_params)
  # 添加颜色hex文字
  if(hex.show){
    text(posX, par("usr")[4]*1.04, labels=colorset, 
         srt=angle, adj=0,
         xpd=T,
         col="black", xpd=T)
  }
  #par(oldPar)
}
if(0){
  colorset.cluster = c(ggsci::pal_npg()(10), "#F2AF1C", "#668C13" ); colorset.cluster
  #
  showColorlist(colorset.cluster)
  showColorlist(colorset.cluster, F)
  showColorlist(colorset.cluster, title="CNS colors", angle=45)
  showColorlist(colorset.cluster, F, title="CNS colors")
}







# ggplot theme ----
# large dot in legend
LargeLegend = function(size=5){
  guides(colour = guide_legend(override.aes = list(alpha = 1,size=size)))
}

# add panel box for ggplot
AddBox = function(...){
  theme(
    panel.border = element_rect(color = "black", size = 1),
    validate = TRUE, 
    ...
  )
}


TopLegend=function(...){
  theme(
    legend.position = "top",                # 将图例放在顶部
    legend.direction = "horizontal",         # 水平排列图例
    legend.justification = c("center", "top"),  # 图例居中
    legend.spacing.x = unit(5, "cm"),       # 增大图例项之间的水平间距
    legend.title = element_blank(),           # 可选：去掉图例标题
    legend.text = element_text( margin = margin(r = 10, t=1), ), #每个小盒子的外间距
    ...
  )
}

# functions ----

#' draw barplot, from a data.frame generated by table(para1, para2), colored by 1st parameter of table()
#' v2.1
#' v2.2 第一参数的空值跳过
#'
#' @param tbl1 data.frame, draw by each column
#' @param colors colors of each row(default NULL, auto-color)
#' @param scale whether scale to 1 or not(default T)
#' @param title the main title of the figure,(is main in the function)
#' @param legendY the position y of legend, adjust as needed, default -0.25
#' @param omit whether to omit some columns
#' @param ... 
#'
#' @return NULL
#' @export
#'
#' @examples
#' 
table2barplot=function(tbl1, colors=NULL,levels=NULL, scale=T, title="", 
                       omit=NULL, xlab="", ylab="", legendTitle=NULL, width=0.9){
  tbl1= tbl1[, which(colSums(tbl1)>0)] #remove all 0 columns
  tbl1= tbl1[which(rowSums(tbl1)>0), ] #remove all 0 rows
  # remove some columns by column names
  if(!is.null(omit)){
    tbl1=tbl1[, setdiff( colnames(tbl1), as.character( omit ) ) ]
  }
  # table to data.frame(wide to long)
  df2=as.data.frame(tbl1)
  if(!is.null(levels)){
    df2$Var1=factor(df2$Var1, levels =levels )#change order
  }
  if(""==ylab){ ylab=ifelse(scale, "Freq", "Count") }
  if(""==xlab){ xlab="Index" }
  
  # draw
  g1=ggplot(df2, aes(x=Var2, y=Freq, fill=Var1))+
    geom_bar(stat="identity", position=ifelse(scale, "fill","stack"), width=width )+
    labs(x=xlab, y=ylab, title=title)+
    theme_classic(base_size = 14)+
    theme(axis.text.x=element_text(angle=60, hjust=1,size=rel(1.2)) )
  if(is.null(colors)){
    return (g1 + scale_fill_discrete( ifelse(is.null(legendTitle), "", legendTitle) ) )
  }else{
    return( g1+scale_fill_manual(legendTitle, values = colors) )
  }
}
if(0){
  table2barplot(
    as.table(t(
      apply(
        table(scObj$time, scObj$seurat_clusters), 
        1, 
        function(x){ x/sum(x) * 1e4})
    )),
    colors = c("0h"="#FFA500", "18h"="#FF1493", "48h"="#4876FF"),
    title="time"
  )
}



#' Classical VolcanoPlot
#' @version v0.2 add more para to set: fig title, x axis label
#' @version v0.3 change parameter xlab to xlab2, to avoid ggplot2::xlab() | ggplot2 3.4.1
#'
#' @param dif a data frame with 3 column: symbol, log2FoldChange, padj
#' @param log2FC threshold, default log2(1.5)
#' @param padj threshold, default 0.05
#' @param label.symbols label dots on the plot, default NA
#' @param label.max label how many dots, default max=30
#' @param cols colors for dots: sig-down(blue), sig-up(red)
#' @param title title of the fig, default ""
#' @param title.base first part of title, default "DEG", then :
#' @param xlab2 x axis label, default NA
#'
#' @return ggplot obj
#' @export
#'
#' @examples
VolcanoPlot=function(dif, log2FC=log2(1.5), padj=0.05, 
                     label.symbols=NULL, label.max=30,
                     cols=c("#497aa2", "#ae3137"), title="",title.base="DEG", xlab2=NA){
  if( all( !c("log2FoldChange", "padj", "symbol") %in% colnames(dif) )){
    stop("Colnames must include: log2FoldChange, padj, symbol")
  }
  rownames(dif)=dif$symbol
  
  # (1) define up and down
  dif$threshold="ns";
  dif[which(dif$log2FoldChange > log2FC & dif$padj < padj),]$threshold="up";
  dif[which(dif$log2FoldChange < (-log2FC) & dif$padj < padj),]$threshold="down";
  dif$threshold=factor(dif$threshold, levels=c('down','ns','up'))
  #head(dif)
  #
  tb2=table(dif$threshold); print(tb2)
  library(ggplot2)
  # (2) plot
  g1 = ggplot(data=dif, aes(x=log2FoldChange, y=-log10(padj), color=threshold)) +
    geom_point(alpha=0.8, size=0.8) +
    geom_vline(xintercept = c(-log2FC, log2FC), linetype=2, color="grey")+
    geom_hline(yintercept = -log10(padj), linetype=2, color="grey")+
    labs(title= ifelse(""==title, "", paste(title.base,":", title)))+
    xlab(if(is.na(xlab2)) bquote(Log[2]*FoldChange) else xlab2 )+
    ylab(bquote(-Log[10]*italic(P.adj)) )+
    theme_classic(base_size = 14) +
    theme(legend.box = "horizontal",
          legend.position="top",
          legend.spacing.x = unit(0, 'pt'),
          legend.text = element_text( margin = margin(r = 20) ),
          legend.margin=margin(b= -10, unit = "pt"),
          plot.title = element_text(hjust = 0.5, size=10)
    ) +
    scale_color_manual('',labels=c(paste0("down(",tb2[[1]],')'),'ns',
                                   paste0("up(",tb2[[3]],')' )),
                       values=c(cols[1], "grey", cols[2]) )+
    guides(color=guide_legend(override.aes = list(size=3, alpha=1))); g1;
  # (3)label genes
  if(is.null(label.symbols)){
    dif.sig=dif[which(dif$threshold != "ns" ), ]
    len=nrow(dif.sig)
    if(len<label.max){
      label.symbols=rownames(dif.sig)
    }else{
      dif.sig=dif.sig[order(dif.sig$log2FoldChange), ]
      dif.sig= rbind(dif.sig[1:(label.max/2),], dif.sig[(len-label.max/2):len,])
      label.symbols=rownames(dif.sig)
    }
  }
  dd_text = dif[label.symbols, ]
  print(dd_text)
  # add text
  library(ggrepel)
  g2=g1 + geom_text_repel(data=dd_text,
                          aes(x=log2FoldChange, y=-log10(padj), label=row.names(dd_text)),
                          #size=2.5, 
                          colour="black",alpha=1)
  g2
}

if(0){
  # 0.
  deg_all=FindMarkers(scObj, ident.1 = "DSS", ident.2 = "WT", group.by="origin", min.pct = 0.001)
  dim(deg_all) #2137    5
  head(deg_all)
  
  #1. data frame with 3 columns: symbol, log2FoldChange, padj
  dif=data.frame(
    symbol=rownames(deg_all),
    log2FoldChange=deg_all$avg_log2FC,
    padj=deg_all$p_val_adj
  )
  
  #2. plot: give DEG max number, select genes order by FC max and min
  VolcanoPlot(dif, padj=0.05, title="DSS vs WT", label.max = 50)
  # dot color for down and up genes
  VolcanoPlot(dif, padj=0.05, title="DSS vs WT", label.max = 50, cols=c("blue", "red"))
  
  
  # Or spicify gene names
  VolcanoPlot(dif, padj=1e-10, title="DSS vs WT -2", 
              label.symbols=dif[ ((abs(dif$log2FoldChange) > 2) & (dif$padj < 1e-50) ) | 
                                   abs(dif$log2FoldChange) > 4,]$symbol )
}



#' VolcanoPlot 的准备函数
#' Aim: 1.prep input for volcano, 2. top genelist, 
#'
#' @param dif FindMarkers results
#' @param n top n genes
#'
#' @return list for 2 aims, for VolcanoPlot
#' @export
#'
#' @examples
getTopGenes4VolcanoPlot=function(dif, n=5){
  dif$gene = rownames(dif)
  dif2 = dif %>% filter( p_val_adj<0.05 & abs(avg_log2FC)> log2(1.5) )
  #1.
  dat.input=data.frame(
    symbol=rownames(dif),
    log2FoldChange=dif$avg_log2FC,
    padj=dif$p_val_adj
  )
  #2.
  genelist=unique(c(
    #by delta
    dif2 %>% top_n(n, wt= avg_log2FC ) %>% pull(gene),
    dif2 %>% top_n(n, wt=-avg_log2FC ) %>% pull(gene),
    #by p value
    dif2 %>% filter( avg_log2FC >0 ) %>% top_n(n, wt=-log(p_val_adj) ) %>% pull(gene),
    dif2 %>% filter( avg_log2FC <0 ) %>% top_n(n, wt=-log(p_val_adj) ) %>% pull(gene)
  ))
  return(list(dat.input, genelist))
}
if(0){
  pdf(paste0(outputRoot, keyword, "_02_1.DEAPA.gDPAU.18h_0h.volcano.pdf"), width=4.5, height = 4.5)
  dat=getTopGenes4VolcanoPlot(RNA.18h_0h)
  VolcanoPlot(dat[[1]], title="18h vs 0h, RNA", label.max = 50, label.symbols = dat[[2]] )
  dev.off()
}
#









# > head(DEG)
#              p_val avg_log2FC pct.1 pct.2     p_val_adj     cluster  gene label
#RPS12 1.273332e-143  0.7298951 1.000 0.991 1.746248e-139 Naive CD4 T RPS12    Up
#RPS6  6.817653e-143  0.6870694 1.000 0.995 9.349729e-139 Naive CD4 T  RPS6    Up
#


color.pals = c("#DC143C","#0000FF","#20B2AA","#FFA500","#9370DB","#98FB98","#F08080","#1E90FF","#7CFC00","#FFFF00",
               "#808000","#FF00FF","#FA8072","#7B68EE","#9400D3","#800080","#A0522D","#D2B48C","#D2691E","#87CEEB","#40E0D0","#5F9EA0",
               "#FF1493","#0000CD","#008B8B","#FFE4B5","#8A2BE2","#228B22","#E9967A","#4682B4","#32CD32","#F0E68C","#FFFFE0","#EE82EE",
               "#FF6347","#6A5ACD","#9932CC","#8B008B","#8B4513","#DEB887")

#
#' multi volcano plot for scRNA-seq
#' @version 0.2 change legend order
#' @version 0.3 add max_overlaps for annotation
#'
#' @param dat Seurat FindAllMarkers returns, must set only.pos = F;
#' @param color.arr color list, default same as Seurat
#' @param onlyAnnotateUp only annote gene symbols for up genes
#' @param log2Foldchang threshold for annotation
#' @param adjp  threshold for annotation
#' @param top_marker gene number for annotation
#' @param max_overlaps annotation label overlapping
#'
#' @return ggplot2 obj
#' @export
#'
#' @examples
multiVolcanoPlot = function(dat, color.arr=NULL, onlyAnnotateUp=T,
                            log2Foldchang=0.58, adjp=0.05, top_marker=5, 
                            max_overlaps=10, width=0.9){
  library(dplyr)
  library(ggrepel)
  # set default color list
  if(is.null(color.arr)){
    len = length(unique(dat$cluster))
    color.arr=scales::hue_pal()(len)
  }
  
  dat.plot <- dat %>% mutate(
    "significance"=case_when(p_val_adj < adjp & avg_log2FC >= log2Foldchang  ~ 'Up',
                             p_val_adj < adjp & avg_log2FC <= -log2Foldchang  ~ 'Down',
                             TRUE ~ 'None'))
  tbl = table(dat.plot$significance)
  print( tbl )
  background.dat <- data.frame(
    dat.plot %>% group_by(cluster) %>% filter(avg_log2FC>0) %>%
      summarise("y.localup"=max(avg_log2FC)),
    dat.plot %>% group_by(cluster) %>% filter(avg_log2FC<=0) %>%
      summarise("y.localdown"=min(avg_log2FC)),
    x.local=seq(1:length(unique(dat.plot$cluster)))
  ) %>% select(-cluster.1)
  #names(background.dat)
  #head(background.dat)
  #dim(background.dat)
  
  #
  x.number <- background.dat %>% select(cluster, x.local)
  dat.plot <- dat.plot%>% left_join(x.number,by = "cluster")
  #names(dat.plot)
  #head(dat.plot)
  
  #selecting top-up and top-down proteins
  dat.marked.up <- dat.plot %>% filter(significance=="Up") %>%
    group_by(cluster) %>% arrange(-avg_log2FC) %>%
    top_n(top_marker,abs(avg_log2FC))
  dat.marked.down <- dat.plot %>% filter(significance=="Down") %>%
    group_by(cluster) %>% arrange(avg_log2FC) %>%
    top_n(top_marker,abs(avg_log2FC))
  dat.marked <- dat.marked.up %>% bind_rows(dat.marked.down)
  #referring group information data
  dat.infor <- background.dat %>%
    mutate("y.infor"=rep(0,length(cluster)))
  #names(dat.infor)
  #dim(dat.infor)
  #head(dat.infor)
  
  ##plotting:
  #setting color by loading local color schemes
  vol.plot <- ggplot()+
    # background
    geom_col(background.dat,mapping=aes(x.local, y.localup),
             fill="grey80", alpha=0.2, width=0.9, just = 0.5)+
    geom_col(background.dat,mapping=aes(x.local,y.localdown),
             fill="grey80", alpha=0.2, width=0.9, just = 0.5)+
    # point plot
    geom_jitter(dat.plot, mapping=aes(x.local, avg_log2FC, #x= should be number, Not string or factor
                                      color=significance),
                size=0.8, width = 0.4, alpha= 1)+
    scale_color_manual(name="significance", 
                       breaks = c('Up', 'None', 'Down'),
                       values = c("#d56e5e","#cccccc", "#5390b5")) + #set color for: Down None   Up
    geom_tile(dat.infor, mapping=aes(x.local, y.infor), #x axis color box
              height = log2Foldchang*1.3,
              fill = color.arr[1:length(unique(dat.plot$cluster))],
              alpha = 0.5,
              width=width) +
    labs(x=NULL,y="log2 Fold change")+
    geom_text(dat.infor, mapping=aes(x.local,y.infor,label=cluster))+
    # Down is not recommend, not meaningful, hard to explain; so prefer dat.marked.up to dat.marked
    ggrepel::geom_label_repel(data=if(onlyAnnotateUp) dat.marked.up else dat.marked, #gene symbol, of up group default
                              mapping=aes(x=x.local, y=avg_log2FC, label=gene),
                              force = 2, #size=2,
                              max.overlaps = max_overlaps,
                              label.size = 0, #no border
                              fill="#00000000", #box fill color
                              seed = 233,
                              min.segment.length = 0,
                              force_pull = 2,
                              box.padding = 0.1,
                              segment.linetype = 3,
                              #segment.color = 'black',
                              #segment.alpha = 0.5,
                              #direction = "x", #line direction
                              hjust = 0.5)+
    annotate("text", x=1.5, y=max(background.dat$y.localup)+1,
             label=paste0("|log2FC|>=", log2Foldchang, " & FDR<", adjp))+
    theme_classic(base_size = 12)+
    
    theme(
      axis.title = element_text(size = 13, color = "black"),
      axis.text = element_text(size = 15, color = "black"),
      axis.line.y = element_line(color = "black", size = 0.8),
      #
      axis.line.x = element_blank(), #no x axis line
      axis.ticks.x = element_blank(), #no x axis ticks
      axis.title.x = element_blank(), #
      axis.text.x = element_blank(),
      #
      legend.spacing.x = unit(0.1,'cm'),
      legend.key.width = unit(0.5,'cm'),
      legend.key.height = unit(0.5,'cm'),
      legend.background = element_blank(),
      legend.box = "horizontal",
      legend.position = c(0.13, 0.77),legend.justification = c(1,0)
    )+
    guides( #color = guide_legend( override.aes = list(size=5) ), #legend circle size
      color=guide_legend( override.aes = list(size=5), title="Change")
    )
  #guides(fill=guide_legend(title="Change"))+ #change legend title
  vol.plot
}
if(0){
#multiVolcanoPlot(DEG, color.pals)
multiVolcanoPlot(scObj.markers.time)
multiVolcanoPlot(scObj.markers.time, onlyAnnotateUp = F)
}



VlnPlot2=function(sce, features=c("nFeature_RNA", "nCount_RNA"), ncol=2, pt.size=0, ...){
  library(ggplot2)
  VlnPlot(sce, features = features,
          pt.size=pt.size, ncol = ncol) &
    geom_boxplot(width=0.2, fill="white", outlier.color =  "#00112200")&
    scale_x_discrete(limits= levels(sce$orig.ident) )
}


library(ggplot2)
FeaturePlot2=function(obj, features, cols = c("lightgrey", 'red'), ncol=1, ...){
  FeaturePlot(obj, features =features, 
              cols=cols,
              ncol = ncol, ... ) & NoLegend() & NoAxes() & theme(
                panel.border = element_rect(color = "black", size = 1)
              )
}
# 效果 https://blog.csdn.net/wangjunliang/article/details/134716690
if(0){
  FeaturePlot2(scObj, features =c(
    "CD3D", "CD4", "CD8A", "CD79A", "NKG7", "GZMB", "CD14", "CD68", "CCR7", 
    "KRT8", "EPCAM", "COL1A2", "COL3A1", "VWF", "MKI67", "CCNB1", "CD34", "SOCS2"
  ), ncol=5)
}



#' Title: Make Sankey plot data from a table(paraLeft, paraRight)
#'
#' @param tbl1 a table produced by table()
#' @param omit omit which rows/paraLeft
#' @omitR omit rownames
#' @omitC omit column names
#'
#' @return
#' @export
#' ref: https://observablehq.com/@d3/sankey
#'
#' @examples
#' getSankeyData( table(mtcars$gear, mtcars$carb))
getSankeyData=function(tbl1, prefix_left="old_", prefix_right="new_", omitR=NULL, omitC=NULL, rm.na=T){
  preL=prefix_left
  preR=prefix_right
  #
  if(!is.null(omitR)){
    tbl1=tbl1[setdiff( rownames(tbl1), omitR), ]
  }
  if(!is.null(omitC)){
    tbl1=tbl1[ , setdiff( colnames(tbl1), omitC)]
  }
  # default, remove all 0 rows and columns
  tbl1=tbl1[rowSums(tbl1)>0, ]
  tbl1=tbl1[ , colSums(tbl1)>0]
  # table to data.frame
  df2=as.data.frame(tbl1)
  df2=df2[which(df2$Freq!=0),]
  #
  df2$Var1=paste0(preL, df2$Var1)
  df2$Var2=paste0(preR, df2$Var2)
  #
  nodes=data.frame(node=unique( c( paste0(preL, rownames(tbl1)),
                                   paste0(preR, colnames(tbl1))) ))
  nodes$index=0:(nrow(nodes)-1) #0-based index, as in JS
  df3=data.frame(
    source=nodes$index[match(df2$Var1, nodes$node)],
    target=nodes$index[match(df2$Var2, nodes$node)],
    value=df2$Freq
  )
  # use color as node in source
  df3$group= nodes$node[(1+df3$source)]
  
  return(list(link=df3, node=nodes))
}


#' Sankey plot from sankeyDt, produced by getSankeyData()
#'
#' @param sankeyDt 
#' @param colors a color list for sankeyDt$node$node
#' depend getSankeyData()
#' version: 2.0 define flow color as source//todo
#'
#' @return
#' @export
#'
#' @examples
#' getSankeyData( table(mtcars$gear, mtcars$carb))
#' sankeyDt2=getSankeyData(table(mtcars$gear, mtcars$carb),"Gear_", "Carb_")
#' sankeyPlot(sankeyDt2 )
#' library(RColorBrewer)
#' mypalette_1=brewer.pal(8,"Set1")
#' sankeyPlot(sankeyDt2, colors=mypalette_1 )
sankeyPlot=function(sankeyDt, colors=NULL){
  library(RColorBrewer)
  if(is.null(colors)){
    #define the color of each nodes(from/source, to/target)
    colors = brewer.pal(8,"Set2")
    #c("#FF0000", "#00FF00", "#0000FF", "#377EB8", "#4DAF4A", "#984EA3", "#FF7F00", "#FFFF33", "#FF00004D", "#0000FF4D")
  }
  #R array to json
  colorsJson=  paste0('d3.scaleOrdinal().domain(', jsonlite::toJSON(sankeyDt$node$node), ').range(',  jsonlite::toJSON(colors) , ')');
  #colorsJson <- 'd3.scaleOrdinal().domain(["pH", "C", "N", "P", "K", "1", "-1"]).range(["#377EB8", "#4DAF4A", "#984EA3"])'
  sankeyNetwork(Links = sankeyDt$link, Nodes = sankeyDt$node,
                Source = "source", Target = "target", Value = "value",
                NodeID = "node",
                LinkGroup = "group", #color of flow
                colourScale = colorsJson, #JS("d3.scaleOrdinal(d3.schemeCategory20);"),
                fontSize = 12, nodeWidth = 30)
}
# test
if(0){
 temp=table(scObj_known2@meta.data$oCluster, scObj_known2@meta.data$seurat_clusters)
 rownames(temp)[rowSums(temp)<10] #check to remove rows with very small numbers
 sankeyPlot( getSankeyData(temp) )
 sankeyPlot( getSankeyData(temp, omitR=c("10", "22", "24", "25", "28", "29") ) )
 sankeyPlot( getSankeyData(temp, omitR=c("10", "22", "24", "25", "28", "29") ), colors= brewer.pal(8,"Set2") )
}




#' 按列求PCA，输出模仿 prcomp
#'
#' @param df0 input a df, PCA on column
#' @param ndims the total eigenvalue to use
#'
#' @return
#' @export
#'
#' @examples
#' 
my_PCA=function(df0, ndims=NULL, scale=F){
  # check params
  if(!is.null(ndims)){
    ndims=min(ndims, ncol(df0));
  }else{
    ndims=ncol(df0)
  }
  
  #1) 减去平均值
  center=apply(df0, 2, mean)
  df1=sweep(x=df0, MARGIN=2, STATS=center, FUN="-")
  # whether scale?
  if(scale){
    df1=scale(df1)
  }
  #2) 计算协方差矩阵
  cor.df1=cov(df1)
  #3) 计算协方差矩阵的特征值和特征向量
  eigen.df1=eigen(cor.df1)
  #4) 特征值默认降序
  #eigen.df1
  #5) 保留最前面的几个特征值
  if(!is.null(ndims)){
    message(">> Use the first ", ndims, " PCs.");
    eigen.df1$values=eigen.df1$values[1:ndims]
    eigen.df1$vectors=eigen.df1$vectors[,1:ndims]
  }
  #6) 原center后的坐标 * 旋转矩阵
  coord.df1=as.matrix(df1) %*% eigen.df1$vectors
  
  # 对比旋转矩阵
  rotation=eigen.df1$vectors #协方差矩阵的特征向量构成的矩阵
  #
  colnames(rotation)=paste0("PC_", 1:ndims)
  rownames(rotation)= colnames(df1)
  #
  colnames(coord.df1)=colnames(rotation)
  rownames(coord.df1)=rownames(df0)
  
  #eigen.df1$values #特征根
  sdev=sqrt(eigen.df1$values) #开方后确实等于 pca.iris$sdev
  # return
  obj=list(
    sdev=sdev,
    rotation=rotation,
    center=center,
    scale=scale,
    x=coord.df1
  )
  class(obj)="my_PCA"
  return(obj)
}
if(0){
  # test
  pca2.iris=my_PCA(iris[,1:4])
  # prcomp() do PCA
  pca.iris=prcomp(iris[,1:4])
  
  # plot 
  coord.df1_=as.data.frame(pca2.iris$x)
  colnames(coord.df1_)=paste0("PC_", 1:4)
  coord.df1_$type=iris$Species
  library(ggplot2)
  ggplot(coord.df1_, aes(PC_1, PC_2, color=type))+
    geom_point()
}





# x=pheatmap(mat, ...)
save_pheatmap_pdf <- function(x, filename, width=7, height=7) {
  stopifnot(!missing(x))
  stopifnot(!missing(filename))
  
  pdf(filename, width=width, height=height)
  grid::grid.newpage()
  grid::grid.draw(x$gtable)
  dev.off()
}
# save_pheatmap_pdf(xx, "./test.pdf",8,12)



# transfer p value for ggplot2 plotting
transPvalue2=function(p0){
  #p0=1.2e-52; p0
  if(p0<0.01){
    p0=formatC(p0, format="e", digits=2);#p0 #"1.2e-52"
    # split by e
    p0=strsplit(p0, "e")[[1]]; #p0 #[1] "1.2" "-52"
    # plot
    label = paste0( 'italic(P)~"="~',p0[1],'~"\u00d7"~10^',p0[2])
  }else{
    p0=round(p0,3); #p0 #保留3位
    label = paste0( 'italic(P)~"=" ~', p0 )
  }
  return(label)
}





#' From 3 columns df to matrix: col1-row, col2-col, col3-value
#' 
#' V2: use sparse matrix to be faster
#'
#' @param df3 a data frame with 3 columns, and 3rd col must be value; col1-2 can be character
#'
#' @return a sparse matrix with row names(col1) and col names(col2)
#' @export
#'
#' @examples
df3toMatrix = function(df3){
  rows.id=df3[,1] |> unique() #row
  cols.id=df3[,2] |> unique() #col
  
  output = Matrix::sparseMatrix(i=match(df3[,1], rows.id), 
                                j=match(df3[,2], cols.id), 
                                x=df3[,3])
  rownames(output)=rows.id
  colnames(output)=cols.id
  
  print(dim(output))
  output
}







#' 对含有NA值的矩阵做PCA：使用完整配对样品算协方差矩阵，再做奇异值分解
#' 
#' * 参考 SYNCSA::pca()，但使用cov而不是cor()
#' * 使用Seurat用的SVD方法求特征根：irlba包
#'
#' v0.2 可用了，至少对于gDPAU来说
#' v0.3 对 协方差矩阵 做(v0.2矩阵分解)svd分解
#' v0.4 add para HVG list; modify cell.min as user set in parameter
#'
#' @param data pA usage matrix
#' @param npcs PC number you want
#' @param min.cell.per.gene at least how many cell per pA. For gDPAU, below 250 will error
#' @param isDraw draw plot or not
#' @param HVG.list HVG list, an array
#' 
CompleteObs_pca3=function(data, npcs=50, HVG.list=c(), min.cell.per.gene=300, isDraw=F){
  # refer SYNCSA::pca()
  
  #0. 根据每列非NA个数筛选变量
  dat=t(data)
  tmp=apply(dat, 2, function(x){
    sum( !(is.na(x)) )
  })
  cell.min=ncol(dat)*0.05;
  message("step0: obs per cell, 5% is ", cell.min)
  if(min.cell.per.gene > 0){ cell.min = min.cell.per.gene}
  message("step0: obs per cell, you set cell.min = min.cell.per.gene = ", cell.min)
  
  # 绘图
  if(isDraw){
    hist(tmp, n=100, main=paste0("Obs number per column\nmin.cell.per.gene=", min.cell.per.gene) )
    abline(v=cell.min, lty=2, lwd=2, col="red")
  }
  #
  keep=tmp > cell.min
  message("step0: keep variable number:")
  print(table(keep))
  dat=dat[, keep]
  dim(dat) #5913
  
  # consider HVG
  if(length(HVG.list)>0){
    message("step0: intersect with HVG list, HVG number=", length(HVG.list))
    message("step0: intersect with HVG list, before, gene=", ncol(dat))
    dat=dat[, intersect(colnames(dat), HVG.list), drop=F]
    message("step0: intersect with HVG list, after, remain gene=", ncol(dat))
  }
  
  
  npcs <- min(npcs, ncol(x = dat) - 1); npcs #计算几个PC
  
  #定义返回值
  res <- list(call = match.call())
  
  #(1) 保存行名/列名
  colnames(dat) <- colnames(dat, do.NULL = FALSE, prefix = "Var.")
  rownames(dat) <- rownames(dat, do.NULL = FALSE, prefix = "Ind.")
  
  #(2) 标准化：对原始值 scale和center，去掉NA，转为矩阵
  cent.norm=function (x, na.rm = FALSE){
    x.cent <- sweep(x, 2, colMeans(x, na.rm = na.rm), "-")
    x.norm <- apply(x.cent^2, 2, sum, na.rm = na.rm)
    x.cent.norm <- sweep(x.cent, 2, sqrt(x.norm), "/")
    return(x.cent.norm)
  }
  dat.norm <- as.matrix(cent.norm(dat, na.rm = TRUE))
  #按列，看是否是NA
  dat.NA <- apply(dat.norm, 2, is.na)
  #对NA填充为0
  dat.norm[dat.NA] <- 0
  
  #(3) 协方差矩阵：对原始值使用完整值计算 列之间的相关系数
  message("step3: cov begin | ", Sys.time())
  COV2 <- cov( dat, use = "pairwise.complete.obs")
  message("step3: cov end . | ", Sys.time())
  
  #如果有NA，就没法继续了: 请提高min.cell.per.gene再试
  NA_number=sum(is.na(COV2))
  message("NA number in COV2: ",  NA_number)
  if(NA_number>0){
    stop("NA still exist in COV matrix! try to increase parameter min.cell.per.gene\n", 
         "now min.cell.per.gene=", min.cell.per.gene)
  }
  
  #(4) 协方差矩阵 做svd分解
  library(irlba)
  pca.results <- irlba (A=COV2, nv = npcs)
  #如果有NA，则报错：BLAS/LAPACK routine 'DLASCL' gave error code -4
  
  #返回值的项: 分解
  res$decomposition <- pca.results
  
  #(5) 返回值的项：标准差
  sdev <- pca.results$d/sqrt(max(1, ncol(COV2) - 1)) #特征根 / 根号(列数 - 1)
  res$sdev=sdev
  
  #(6) 返回值的项：特征值及其解释百分数
  # 取特征值的非负值: 奇异值都是特征值的绝对值
  eig <- pca.results$d
  #计算特征值占总和的百分比、累计百分比
  res.eig <- data.frame(Eigenvalues = eig, Perc.Inertia = eig/sum(eig), 
                        Cum.Inertia = cumsum(eig/sum(eig)))
  #给行名：PC_1-4
  rownames(res.eig) <- paste("PC_", 1:length(eig), sep = "")
  res$eigenvalues <- res.eig
  
  #(7) 返回值的项：行(obs)的新坐标
  #新行坐标：列中心化后的矩阵 * 特征向量(非负特征值对应的特征向量)
  ind.coord <- dat.norm %*% pca.results$v
  #给列名：PC_1,
  colnames(ind.coord) <- paste("PC_", 1:ncol(ind.coord), sep = "")
  res$cell.embeddings <- ind.coord
  
  #(8) 返回值的项：列(var)的新坐标
  var.coord <- pca.results$v
  #给列名：PC_1,
  colnames(var.coord) <- paste("PC_", 1:ncol(var.coord),  sep = "")
  #给行名：原始列名
  rownames(var.coord) <- colnames(dat)
  res$feature.loadings <- var.coord
  
  #(9) 给类名，返回
  class(res) <- "pcaWithNA"
  return(res)
}
if(0){
  result = CompleteObs_pca3(gDPAU)
}







## future_sapply ====
# R并行实例：必须是先后顺序无关的任务
# https://zhuanlan.zhihu.com/p/493477082
HowToUseMutiCore = function(){
  library(future)
  library(future.apply)
  availableCores() #总核心数 144
  nbrOfWorkers() #当前R能使用几个核 1
  plan(multisession, workers=8)
  message("outside>>how many cores can use now: ", nbrOfWorkers()) #8
  
  results2 = future_sapply(1:nrow(counts), function(i){
    if(i %% 200==0){ message(Sys.time(), " |future| i=",i, "/", nrow(counts) ) }
    row.var=NA
    if(not.const[i]){
      # calc std: (x-xBar)/sqrt(var_expected)
      val=counts[i, ] |> unlist()
      val=val[!is.na(val)]
      row.counts.std = (val - hvf.info$mean[i]) / sqrt(hvf.info$variance.expected[i])
      # clip to a maximum
      row.counts.std[row.counts.std>clip.max]=clip.max
      
      # 计算方差
      row.var=var( row.counts.std, na.rm = T )
    }
    # 返回结果
    row.var #如果返回NA，需要去掉NA才和 table(not.const) 结果一致
  })
  plan(sequential) #恢复单线程
  nbrOfWorkers() ##当前R能使用几个核
}





#' Stack VlnPlot
#'
#' @param obj Seurat object
#' @param features gene list
#' @param flip default: cluster on x, gene symbol on y and right side
#' @param ... 
#'
#' @return ggplot2 obj
#' @export
#'
#' @examples
StackVlnPlot=function(obj, features, flip=T, ...){
  VlnPlot(obj, features = features, pt.size = 0,
          stack =T, flip = flip, ...) &
    theme(
      legend.position = "none",
      axis.ticks.y = element_blank(),
      axis.text.y = element_text(size=10, vjust = 1, hjust = 1),
      strip.text.y = element_text(size=12, hjust = 0),
    )
}









#http://www.cookbook-r.com/Manipulating_data/Summarizing_data/
## Summarizes data.
## Gives count, mean, standard deviation, standard error of the mean, and confidence interval (default 95%).
##   data: a data frame.
##   measurevar: the name of a column that contains the variable to be summariezed
##   groupvars: a vector containing names of columns that contain grouping variables
##   na.rm: a boolean that indicates whether to ignore NA's
##   conf.interval: the percent range of the confidence interval (default is 95%)
summarySE = function(data=NULL, measurevar, groupvars=NULL, na.rm=FALSE,
                     conf.interval=.95, .drop=TRUE) {
  library(plyr)
  
  # New version of length which can handle NA's: if na.rm==T, don't count them
  length2 = function (x, na.rm=FALSE) {
    if (na.rm) sum(!is.na(x))
    else       length(x)
  }
  
  # This does the summary. For each group's data frame, return a vector with
  # N, mean, and sd
  datac = ddply(data, groupvars, .drop=.drop,
                .fun = function(xx, col) {
                  c(N    = length2(xx[[col]], na.rm=na.rm),
                    mean = mean   (xx[[col]], na.rm=na.rm),
                    sd   = sd     (xx[[col]], na.rm=na.rm)
                  )
                },
                measurevar
  )
  
  # Rename the "mean" column    
  datac = rename(datac, c("mean" = measurevar))
  
  datac$se = datac$sd / sqrt(datac$N)  # Calculate standard error of the mean
  
  # Confidence interval multiplier for standard error
  # Calculate t-statistic for confidence interval: 
  # e.g., if conf.interval is .95, use .975 (above/below), and use df=N-1
  ciMult = qt(conf.interval/2 + .5, datac$N-1)
  datac$ci = datac$se * ciMult
  
  return(datac)
}







#' Show the position of a cluster on umap
#'
#' @version 0.2 finx spell
#'
#' @param scObj 
#' @param clusterId 
#' @param slot default seurat_clusters
#' @param color highlight color, default darkred
#'
#' @return
#' @export
#'
#' @examples
#' ShowCluster(scObj, 17)
#' ShowCluster(scObj, "BL1Y", slot="sample")
#' ShowCluster(scObj, "BL1Y", slot="sample", color="purple")
ShowCluster = function(scObj, clusterId, slot="seurat_clusters", color="darkred"){
  df2 = as.data.frame(scObj@meta.data);
  DimPlot(scObj, label = F, #group.by = "sample", 
          #cells.highlight = df2[which(df2[, slot] == clusterId), "cell"],
          cells.highlight = rownames( df2[which(df2[, slot] == clusterId), ]),
          cols.highlight = color, cols = "grey")+ #c("darkred", "darkblue")
    labs(title=paste0(slot, ": ", clusterId))+
    theme(
      legend.position = "none"
    )
}











#' Add text to ggplot2 figures
#'
#' @param label text you want to put on figure
#' @param x position x, left is 0, right 1
#' @param y position y, bottom is 0, up 1
#' @param color text color
#' @param size font size
#'
#' @return
#' @export
#'
#' @examples
AddText=function(label="RNA cluster",x = 0.18,y = 0.035, color="red", size=12){
  library(grid)
  grid.text(label=label, x = x, y = y, 
            gp=gpar(col=color, fontsize=size,
                    draw=TRUE,just = "centre"))
}
if(0){
  # method1
  ggplot(mtcars, aes(mpg, wt)) + geom_point(); AddText("my note")
  # method2
  p1=ggplot(mtcars, aes(mpg, wt)) + geom_point() + theme_classic()
  print(p1)
  print(AddText("my note"))
  print(AddText("another text", x=0.7, y=0.8, color = "navy"))
}







Rlist2csv


#' R list to csv used in metascape
#' 
#' @version 0.2 文件名不能覆盖
#'
#' @param gene_list R list with names and character values
#' @param output.file output filename, optional
#'
#' @return
#' @export
#'
#' @examples
Rlist2csv=function(gene_list, output.file=NULL){
  # 将列表转换为数据框，填充缺失值
  gene_df <- do.call(rbind, lapply(gene_list, function(x) {
    length(x) <- max(sapply(gene_list, length))  # 填充至最大长度
    return(x)
  })) |> t() |> as.data.frame()
  
  # 将数据框的列名设置为列表的名称
  colnames(gene_df) <- names(gene_list)
  
  # 将NA替换为空字符""
  gene_df[is.na(gene_df)]=""
  
  if(! is.null(output.file)){
    if(file.exists(output.file)){
      stop("Output file exists! Please change to a new filename:\n", output.file)
    }
    write.csv(gene_df, file=output.file, row.names = FALSE, quote = F)
    print(sprintf("save csv file to: %s", output.file))
    return(1)
  }else{
    return(gene_df)
  }
}
if(0){
  # 创建示例列表
  gene_list <- list(
    GeneA = c("A1", "A2", "A3"),
    GeneB = c("B1", "B2"),
    GeneC = c("C1", "C2", "C3", "C4")
  )
  
  Rlist2csv(gene_list)
  Rlist2csv(gene_list, "xx.geneset.csv")
}








#' barplot up and down gene counts
#'
#' @todo 有待优化：适应更多分组
#'
#' @param dat.18h_0h 
#' @param dat.48h_0h 
#' @param dat.48h_18h 
#' @param log2fc_threshold 
#' @param p_val_threshold 
#' @param vjust.up 
#' @param vjust.down 
#' @param title 
#'
#' @return
#' @export
#'
#' @examples
BarPlot_UpDown=function(dat.18h_0h,
                        dat.48h_0h,
                        dat.48h_18h,
                        log2fc_threshold=log2(1.5), p_val_threshold=0.05,
                        vjust.up=-0.3, vjust.down=1.2,
                        title="RNA | time"){
  #(0) para settings
  #install.packages("UpSetR")
  stopifnot(log2fc_threshold>=0)
  #
  stopifnot(p_val_threshold>0 & p_val_threshold<1)
  if(p_val_threshold>0.05){
    warning("p_val_threshold>0.05, please check this setting again!", immediate. = T)
  }
  
  #(1) get gene number in up and down: avg_log2FC
  getDEG_up_down=function(dat, rowname=""){
    #dat=RNA.48h_18h
    dat=dat[which(dat$p_val_adj<p_val_threshold & abs(dat$avg_log2FC)>log2fc_threshold ),]
    up=nrow(dat[which(dat$avg_log2FC>0),])
    down=nrow(dat[which(dat$avg_log2FC<0),])
    data.frame(up=up, down=down, row.names = rowname)
  }
  
  #(2)call function
  dif = NULL;
  dif = rbind( dif, getDEG_up_down(dat.18h_0h, rowname = "h18_0"))
  dif = rbind( dif, getDEG_up_down(dat.48h_0h, rowname = "h48_0"))
  dif = rbind( dif, getDEG_up_down(dat.48h_18h, rowname = "h48_18"))
  dif$labels =rownames(dif)
  
  #(3) wide to long
  dif=reshape2::melt(dif)
  
  #(4) plot
  ggplot(dif, aes(x=labels, y=ifelse(variable=="up", value, -value), fill=variable ) )+
    geom_bar(stat="identity")+
    geom_text(
      aes(label=value,
          #vjust=ifelse(variable=="up", -0.3, 1.2),
          vjust=ifelse(variable=="up", vjust.up, vjust.down),
      ),
      size=4 #number font size
    )+
    scale_fill_manual(name="Change", values = c("#ae3137", "#497aa2"),
                      breaks = c("up", "down"),
                      labels = c("Up", "Down"),
    )+
    scale_y_continuous(
      labels=abs,
      expand=expansion(mult=c(0.1, 0.1))
    )+
    #coord_flip()+
    labs(x="", y="Gene number", title=title)+
    theme_classic(base_size = 12)+
    theme(
      axis.text.x = element_text(angle = 60, hjust = 1, size=12),
      axis.text.y = element_text(size=12),
    )
}
if(0){
  # all RNA genes
  BarPlot_UpDown(RNA.18h_0h, RNA.48h_0h, RNA.48h_18h, title="RNA")
}











#' RNA density plot of a given features under group.by, with ks test p values
#'
#'
#' @param obj Seurat object
#' @param group.by like time
#' @param features gene array
#' @param cols colors, must equal length as group.by unique values
#' @param max.y bottom panel: ylim max
#' @param xlab top panel: xlab
#' @param ylab top panel: ylab
#' @param title main for both fig
#' @param bw bottom panel: band width
#'
#' @return  plot 2 figure using base R; return list of expression value by group.by, if left value provided
#' @export
#'
#' @examples
DensityPlot=function(obj,
                     group.by="time", 
                     features=NULL,
                     cols=c("#FFA500", "#FF1493", "#4876FF"),
                     bw=0.02,
                     max.y=12,
                     xlab="Expression", 
                     ylab="Cumulative fraction",
                     title="All genes"){
  # params
  #1)
  cellinfo=obj@meta.data
  #2)
  if(! group.by %in% colnames(cellinfo)){
    stop(group.by, " not in cellinfo")
  }
  clazz=unique(cellinfo[, group.by])
  message(">>group.by: ", group.by, ", level: ", length(clazz))
  print(clazz)
  #3)
  if(is.null(features)){
    features=rownames(obj)
  }
  message(">>features size:", length(features))
  
  #(1) get cid of each group
  cid_list = lapply( split(cellinfo, cellinfo[, group.by]), function(x){
    x$seurat_cid
  })
  
  #(2) sub set RNA matrix by features in each group, return is RNA array of each gene in this set
  dat.sub=obj@assays$RNA@data[features,]
  dat.use = lapply(clazz, function(x){
    dat.sub[, cid_list[[x]] ] |> as.numeric()
  })
  
  #(3) calc ks.test only when group has 2 uniq values
  if( 2 == length(clazz) ){
    rs.test=ks.test( dat.use[[1]], dat.use[[2]] )
    p=rs.test$p.value;p
    p0=formatC(p, format = "e", digits = 2) #保留2位有效数字
    p0
  }
  
  #(4) plot1: 累计概率密度图 of each group
  oldPar=par(no.readonly = T)
  par(mfrow = c(2, 1))  # 设置 2 行 1 列的布局
  plot(NULL, verticals = TRUE, do.points = FALSE, #画竖线，不画点
       cex=1, 
       xlim=c(0, 1),
       ylim=c(0, 1),
       #xaxs ='i',
       #yaxs ='i',
       main= paste0(title, "\nn=", length(features)),
       mgp=c(2,0.6,0),
       xlab=xlab,
       ylab=ylab)
  abline(v=0.5, col="grey", lty=2)
  abline(h=0.5, col="grey", lty=2)
  for(i in 1:length(clazz) ){
    group.name = clazz[i]
    val=ecdf(dat.use[[group.name]])
    lines(val, col=cols[i], 
          verticals = TRUE, do.points = FALSE, cex=1)
  }
  # p value
  if( 2 == length(clazz) ){
    text(x=0.1, y=0.8, labels=paste0("KS test\nP=", p0))
  }
  #
  legend(x=0.7, y=0.35,
         box.col = NA, bg = NA,
         legend=clazz,
         col=cols,
         pch=15)  # specify the point type to be a square
  
  #(5) plot2: density plot in each group
  plot(NULL, xlim=c(0, 1), ylim=c(0, max.y), mgp=c(2,1,0),
       xlab=paste0(xlab, " Bandwidth=", bw), ylab="Density",
       main=paste0(title, "\nn=", length(features)))
  for(i in 1:length(clazz) ){
    group.name = clazz[i]
    message(">>density for i=",i, ", group.name=", group.name)
    val=dat.use[[group.name]]
    lines(density( val, bw=bw), lwd=1, col=cols[i])
  }
  par(oldPar)
  
  #(6) 返回数据: 按分组的表达量值
  return(invisible(dat.use)) #没有左值时隐藏返回值
}
if(0){
  DensityPlot(scObj, group.by="time", features =gene.clusterR4, title="Gene cluster R4")
}











colors.cluster=c("#E64B35", "#4DBBD5", "#3C5488", "#DE7417")

#' 按分组，求给定基因的avg RNA。x is 分组； y is geneset的 avg
#'
#' @param obj Seurat obj
#' @param group.by on axis, like seurat_clusters
#' @param geneset.list geneset list，提供三个 DEG geneset list
#' @param cols color set for each gene set
#' @param xlab x label
#' @param ylab y label
#' @param title main
#' @param y_lim ylim
#' @param legend.x legend pos x
#' @param legend.y legend pos y
#'
#' @return
#' @export
#'
#' @examples
AvgLinePlot=function(obj,
                     group.by="seurat_clusters", #按细胞分组，求每个位置的三个gene set的均值
                     geneset.list=NULL, #list()三个APA gene cluster
                     cols=c("#E64B35", "#4DBBD5", "#3C5488"),
                     y_lim=c(0, 5),
                     legend.x=0, legend.y=0.5,
                     xlab="Cell Cluster", 
                     ylab="Average Expression",
                     title=""){
  # params
  #1)
  cellinfo = obj@meta.data
  #2)
  if(! group.by %in% colnames(cellinfo)){
    stop(group.by, " not in cellinfo")
  }
  clazz=unique(cellinfo[, group.by])
  message(">>group.by: ", group.by, ", level: ", length(clazz))
  #3)
  if(is.null(geneset.list)){
    geneset.list=rownames(APA.mat)
  }
  message(">>geneset.list size:", length(geneset.list), ", gene size:", length( unlist(geneset.list) ))
  
  #(1) get cid of each group
  cid.group = lapply( split(cellinfo, cellinfo[, group.by]), function(x){
    x$seurat_cid
  })
  
  #(2) sub set APA matrix by geneset in each group, return is RNA matrix
  dat.plot=sapply(names(cid.group), function(x){
    #x is cluster 0
    cids =  cid.group[[x]]
    sapply( names(geneset.list), function(y){
      # y is geneset names
      geneset = geneset.list[[y]]
      tmp = obj@assays$RNA@data[geneset, cids] |> as.numeric()
      tmp2=mean( exp(tmp)-1 )
      log(tmp2+1)
    })
  }) |> t() |> data.frame()
  
  #(3) plot
  plot(NULL, xlim=c(0, length(clazz)-1), ylim=c(y_lim[1], y_lim[2]),
       mgp=c(2,1,0),
       main=title, xlab=xlab, ylab=ylab)
  for(i in 1:ncol(dat.plot) ){
    geneset.name = colnames(dat.plot)[i]
    message(">>density for i=", i , ", geneset =", geneset.name )
    #
    avg.val = dat.plot[, i]
    lines( 0:(nrow(dat.plot)-1), avg.val, type="o", pch=19, col=cols[i], cex=0.8, lwd=1.5,)
  }
  legend(x=legend.x, y=legend.y,
         box.col = NA, bg = NA,
         #title="Gene Cluster",
         legend=names(geneset.list),
         col=cols,
         ncol = 3,
         pch=19)
}
if(0){
  pdf(paste0(outputRoot, "_02_9.gDPAU.time.geneCluster_on_CellCluster.lines.pdf"), width=4.2, height = 4.0)
  AvgLinePlot(scObj,
              group.by="seurat_clusters", #按RNA对细胞分群，求每个位置的三个gene set的均值
              geneset.list=gene.list, #list()三个APA gene cluster
              cols=colors.cluster,
              y_lim = c(0.5, 3.2),
              legend.x=1, legend.y = 1.0,
              title = "DEG gene cluster | time")
  dev.off()
}
if(0){
  pdf(paste0(outputRoot, "_02_9.RNA.time.4_geneCluster_on_CellCluster.lines.pdf"), width=4.2, height = 4.0)
  AvgLinePlot(scObj,
              group.by="seurat_clusters", #按RNA对细胞分群，求每个位置的三个gene set的均值
              geneset.list=gene.list, #list()三个APA gene cluster
              cols=colors.cluster,
              y_lim = c(0.4, 3.5),
              legend.x=0, legend.y = 3.7,
              title = "DEG gene cluster | time")
  dev.off()
}
#





#' 计算一系列基因的 RNA mean score/cell，并可视化(pca/umap)
#'  
#'
#' @param obj Seurat obj
#' @param APA_df APA matrix, like gDPAU
#' @param features gene list
#' @param reduction umap or pca
#' @param legendTitle legend title
#' @param pt.size point size
#' @param dims for pca dims, default c(1,2)
#' @param title.prefix title prefix
#' @param cols colors for gridient: c(low, high, NA)
#'
#' @return ggplot2 obj
#' @export
#'
#' @examples
FeatureScorePlot = function(obj,
                            features=NULL, #gene list
                            reduction = "umap",
                            legendTitle="RNA",
                            pt.size = 0.1,
                            dims=c(1,2),
                            title.prefix="",
                            score.name="score",
                            #cols = c("#E64B35", "#4DBBD5", "#3C5488") 
                            cols = c("blue", "red", "#efefef")
){
  #(0) para settings
  if( is.null(features) ){
    stop("features is null!")
  }
  
  obj = AddModuleScore(obj, features=list(features), name="score.name")
  
  #(2) calc score: mean APA of geneset
  #apa.per.cell = colMeans(APA_df[features, ], na.rm = T)
  
  #(3) add pA usage to Seurat Object
  #obj@meta.data$apa01 = as.numeric( apa.per.cell )
  #message("1> NA number for geneset ", title.prefix, ":")
  #tb=table(is.na(obj@meta.data$apa01) )
  #print(tb)
  
  #(4) plot
  Seurat::FeaturePlot(obj, features = "score.name1",  reduction = reduction, dims=dims,
                      pt.size = pt.size)+
    ggtitle( sprintf("%s", title.prefix) )+
    scale_color_gradient(name=legendTitle, low = cols[1], high = cols[2], na.value = cols[3])
}
if(0){
  plot002 = function(features=gene.clusterR1,
                     title.prefix="DEG Gene clusterR1",
                     reduction = "pca",
                     color.high=colors.cluster[1],
                     ...){
    FeatureScorePlot(scObj, features=features,
                         title.prefix=title.prefix,
                         reduction = reduction,
                         cols = c("#efefef", color.high, "black"),...)
    
  }
  plot002(gene.clusterR1, "DE Gene clusterR1", "umap", colors.cluster[1]) +
    plot002(gene.clusterR1, "DE Gene clusterR1", "pca", colors.cluster[1])
}
#









# 模拟输入数据 GSVA的输出结果，包含name和t两列
rs1=data.frame(
  name=c('term1', 'term2', 'term3', 'term4', 'term5', 'term6', 'term7', 'term8'),
  t=c(-20,-10,2,5,15, 16,25,30)
)
head(rs1)

# 绘图函数
drawGSVA=function(data, n=10){
  #n=3 #20
  data_0 = rbind(
    data[order(data$t,decreasing = T),][1:n,], #选择t值最极端的2*n个
    data[order(data$t,decreasing = F),][1:n,])
  # t的最值，用于优化坐标轴，默认注释掉，不用
  #a = round(min(data_0$t));  b = round(max(data_0$t))
  
  library(ggplot2)
  # 画barplot
  p=ggplot(data_0,aes(x=reorder(name,t),y=t,fill=t))+
    geom_bar(stat = "identity",colour="black",width = 0.78,position = position_dodge(0.7))+
    xlab("")+ylab("t value of GSVA score") +
    # scale_y_continuous(breaks = seq(a,b,(b-a)/6))+
    coord_flip() # 翻转xy轴
  
  # 主题修饰
  p=p+theme_bw()+
    theme(panel.grid.major.y = element_blank(),panel.grid.minor.y = element_blank(),
          axis.text.y = element_blank(),panel.border = element_blank(),
          axis.ticks.y = element_blank(),axis.line.x = element_line(),
          axis.text.x = element_text(face="bold"),axis.title.x = element_text(face="bold"))
  # 加上文字
  p2=p+geom_text(aes(y=ifelse(t>0,-1,1),label=name), #文字的y坐标。旋转后
                 hjust=ifelse(data_0$t>0,1,0), #按照t值正负，水平调整文字左右对齐
                 fontface=4,size=3.8
                 )+
    scale_fill_gradient2(low="#366488",high="red",mid="white",midpoint = 0,name="t")+
    # ylim(-60,60) + # 设置y轴的范围
    theme(legend.text = element_text(face="bold"),legend.title = element_text(face="bold"),
          # legend.position = c(0.9,0.3),
          legend.direction = "vertical")
  return(p2)
}

# 测试
# drawGSVA(rs1, n=3)










#' Draw UMAP or tSNE plot with circle backgrounded text
#' v2 修改xlab和ylab；不想要c开头，直接用数字
#'
#' @param sce
#' @param group.by
#' @param reduction
#' @param isRaster
#' @param show.legend
#' @param theme.use
#' @param par.geom_point
#' @param par.geom_text
#' @param par.circle
#' @param title
#' @param colSet
#' @param withPrefix 前缀
#'
#' @return
#' @export
#'
#' @examples
#' DimPlot_Circle(sce, title="pbmc_3k") #default umap
#' DimPlot_Circle(sce, reduction = "tsne", title="pbmc_3k tSNE") #tsne
#' DimPlot_Circle(sce, reduction = "pca", title="pbmc_3k PCA") #pca
DimPlot_Circle=function(sce,
                    group.by="seurat_clusters",
                    reduction="umap",

                    isRaster=T,
                    show.legend=F,
                    theme.use=theme_classic,
                    par.geom_point=list(size=0.3),
                    par.geom_text = list(size=4, color="black"),
                    par.circle=list(
                      size=10, #radisu of ring
                      stroke=1.2, #width of ring
                      #color : for ring
                      #fill="white", alpha=0.8,# alpha may affect lines, so set alpha in fill
                      fill="#FFFFFF66" #fill color, last 2 digits is alpha(0.6->#99)
                    ),
                    title="UMAP plot",
                    withPrefix="c",
                    colSet=NULL){
  # get coord and cluster
  umap_data = cbind(
    Embeddings(sce, reduction =reduction)[,1:2],#coord
    data.frame(cluster=as.data.frame(sce@meta.data)[, group.by] ) # cluster
  )
  colnames(umap_data)=c("Dim1", "Dim2", "cluster")
  # head(umap_data)

  # get coord for labels
  dat.plot.label=as.data.frame(t(sapply(
    split(umap_data[,1:2], umap_data[,3]),
    function(x){
      apply(x, 2, median)
    }
  )))
  dat.plot.label$cluster=rownames(dat.plot.label)
  # label circle r
  dat.plot.label$r=1

  if(withPrefix!=""){
    dat.plot.label$notion=paste0(withPrefix, ifelse( as.numeric(dat.plot.label$cluster)>=10,
                                            dat.plot.label$cluster,
                                            paste0("0", dat.plot.label$cluster)))
  }else{
    # no prefix
    dat.plot.label$notion= as.numeric(dat.plot.label$cluster)
  }
  # plot settings
  if(isRaster){
    my.ggPoint <- ggrastr::geom_point_rast
  }else{
    my.ggPoint <- geom_point
  }

  # plot
  g1=ggplot(umap_data, aes(x=Dim1, y=Dim2, color=cluster))+
    do.call(my.ggPoint, c( list(show.legend=show.legend), par.geom_point) )+
    theme.use(base_size = 14)+
    do.call(my.ggPoint, c(list(aes(Dim1, Dim2, color=cluster), data=dat.plot.label,
                               show.legend = F,
                               shape=21), par.circle ) # shape=21 is ring
    )+
    do.call(geom_text, c(list(aes(Dim1, Dim2, label= notion ), data=dat.plot.label,show.legend = F),
                         par.geom_text))+
    labs(title=title, 
        x=sprintf("%s_1", toupper(reduction)),
        y=sprintf("%s_2", toupper(reduction)),
    )+
    theme( plot.title = element_text(hjust = 0.5) )
  if(!is.null(colSet)){ #set colors
    g1=g1+scale_color_manual(values=colSet)
  }
  return(g1)
}
# test
if(0){
    g1=DimPlot_my(scObj,
              reduction = "umap",
              par.circle=list(
                size=8, #点的半径
                stroke=1.1, #设置边的宽度
                # alpha=0.5,# alpha会影响到边框线，不如直接给fill设置不透明颜色
                fill="#FFFFFF77" #填充色，后两位是不透明度(0.6->#99)
              ),
              par.geom_text = list(size=3, color="black"),
              colSet = colorset.cluster,
              title="CD4+T"); g1
}



# 1). HVG, Scale, PCA
Feature_scale_PCA=function(object, nfeatures=2000, scale.all=F){
  object <- FindVariableFeatures(object = object, nfeatures=nfeatures)
  if(scale.all){
	genelist=rownames(object)
  }else{
	genelist=VariableFeatures(object)
  }
  object <- ScaleData(object = object, features = genelist)
  object <- RunPCA(object=object, features=VariableFeatures(object))
  return(object)
}

# 2). cellCluster, UMAP
Neighbor_cluster_umap = function(object, dims, resolution){
  object <- FindNeighbors(object = object, dims=dims)
  object <- FindClusters(object = object, resolution = resolution)
  object <- RunUMAP(object = object, dims=dims)
  return(object)
}
if(0){
  scObj=Feature_scale_PCA(scObj, nfeatures=3000)
  # ElbowPlot(scObj, ndims=50)
  scObj=Neighbor_cluster_umap(scObj, 1:30, 0.5)
}





# vs code & R session in tmux, for plot using
if(0){
  dev.off()

  #install.packages("httpgd")
  library(httpgd)

  #hgd()
  hgd(port = 10086)
}

restart_httpgd <- function(host = "127.0.0.1", port=10086) {
  while (dev.cur() > 1) dev.off()
  library(httpgd)
  hgd(host = host, port=port)
}
if(0){
  # 以后断网后： 
  restart_httpgd()
}
