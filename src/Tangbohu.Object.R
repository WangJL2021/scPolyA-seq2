############ define S4 class #################

Tangbohu= setClass(
  Class = "Tangbohu", 
  slots=list(
    meta.data='data.frame', # cellInfo
    RNA='list', # RNA: counts, data(log2, 1e6)
    APA='list', # APA: counts, data, apaSite, DPAU, gDPAU
    version="character" #v0.1
  )
)


############ define methods #################

# methods starts with Tbh. as prefix, except R default methods like show, dim, nrow, ...
# methods names use CamelFormat after prefix: Seurat::CreateSeuratObject

setMethod(
  f = "show",
  signature = "Tangbohu",
  definition = function(object) {
    message("Class ", class(object)[1],", version ", object@version);
    message("slotNames:", paste0(slotNames(object), collapse=", ") );
    message("  |-dim(meta.data): ", paste0( dim(object@meta.data), collapse=", ") );
    message("  |-df names in RNA: ", sprintf("%s, ", names(object@RNA)),
            "| dim(counts): ", paste0( dim(object@RNA$counts), collapse=", " ) );
    message("  |-df names in APA: ", sprintf("%s, ", names(object@APA)),
            "| dim(counts): ", paste0( dim(object@RNA$counts), collapse=", ") );
    #print(table(object@meta.data$cellType));
    #print(table(object@meta.data$cellCycle));
  }
)





############ Data & plot methods #################
if(0){
  options(width=200)

  # settings
  outputRoot="/data/wangjl/scPolyA-seq2/chenxi/PBMC/Tangbohu/"
  keyword="demo"
  
  # color settings
  colorset.time=c("0h"="#FFA500", "18h"="#FF1493", "48h"="#4876FF");
  colorset.cycle=c(G1="#3AC96D", S="#FDE725", G2M='deeppink')
  #
  
  
  # (1) loading data
  # 1) load rnaM
  library(Seurat)
  scObj=readRDS("/data/wangjl/scPolyA-seq2/chenxi/PBMC/UMAP/star_solo/scObj_final-PBMC_8plates.Star_Solo_PC25res0.8.CellCycle.withDEG.Seurat.Rds")
  
  # rm c(10,11)
  scObj=subset(scObj, seurat_clusters %in% c(0:9) )
  scObj@meta.data$seurat_clusters=scObj@meta.data$seurat_clusters |> droplevels()

  DimPlot(scObj, label=T)
  #
  rnaM=scObj@assays$RNA@counts
  
  # 2) Cell info
  cellInfo=scObj@meta.data
  rownames(cellInfo)=cellInfo$cid
  cellInfo[1:3, ]
  
  # get UMAP
  coord = FetchData(scObj, vars=c("cid","UMAP_1", "UMAP_2", "PC_1", "PC_2"))
  rownames(coord)=coord$cid
  coord=coord[cellInfo$cid, ]
  head(coord)
  
  cellInfo=cbind(cellInfo, coord[, -1])



  # 2B) get cid of Act and Rest
  scObj_2=subset(scObj, seurat_clusters %in% c(0:8) )
  scObj_2@meta.data$seurat_clusters=scObj_2@meta.data$seurat_clusters |> droplevels()
  DimPlot(scObj_2, label=T)

  scObj_2$status="Rest"
  scObj_2@meta.data[which(scObj_2$seurat_clusters %in% 1:4),]$status="Act"
  table(scObj_2@meta.data$status)
  #Act Rest 
  #1535 1372

  library(dplyr)
  cid.Act= scObj_2@meta.data |> filter(status=="Act") |> pull("cid")
  cid.Rest= scObj_2@meta.data |> filter(status=="Rest") |> pull("cid")
  cid.Act |> str()  # 1:1535
  cid.Rest |> str() # 1:1372

  cid.Act18h= scObj_2@meta.data |> filter(status=="Act") |> filter(time=="18h") |> pull("cid")
  cid.Rest0h= scObj_2@meta.data |> filter(status=="Rest") |> filter(time=="0h") |> pull("cid")
  str(cid.Act18h) #945
  str(cid.Rest0h) #680


  

  # 3) load pA site
  #apaSite=read.table("/data/wangjl/scPolyA-seq2/chenxi/PBMC/annotate/pasPostions_siteAndIncludes_PY_chr_location_rmMT_noInnerPrime_CellCounts_symbol_pASignalsDistance_tandem.bed",
  #           header = T, sep="\t", stringsAsFactors = F) #这个加最后一列tandem的bed不再使用，使用原始pA注释的位置。
  apaSite=read.table("/data/wangjl/scPolyA-seq2/chenxi/PBMC/annotate/pasPostions_siteAndIncludes_PY_chr_location_rmMT_noInnerPrime_CellCounts_symbol_pASignalsDistance.bed",
             header = T, sep=" ", stringsAsFactors = F)
  row.names(apaSite)=apaSite$pasName
  apaSite[1:3, ]
  # table(apaSite$tandem)

  # get pA number per genes
    # rm ENS genes
    dat.pA_num=table(apaSite[which(!startsWith(apaSite$symbol, "ENST")),]$symbol) |> as.data.frame()
    colnames(dat.pA_num)=c("gene", "pANum")
    head(dat.pA_num)
    # . means intergenic region, rm
    dat.pA_num=dat.pA_num[which(dat.pA_num$gene!="."),]
    dim(dat.pA_num) # 11027     2
    table(dat.pA_num$pANum)
    #  1    2    3    4    5    6    7    8    9   10   11   12   13   14   15   16   17   18   19   20   21   22   23   24   25   26   28   29   30   34   45   59  121 
    #4951 2317 1252  776  492  320  235  174  115   71   54   57   48   40   22   19   11   13   17    6    3   12    2    3    2    5    2    2    1    1    2    1    1 
    head(dat.pA_num)




  
  # 4) load pA matrix
  apaM=read.table("/data/wangjl/scPolyA-seq2/chenxi/PBMC/annotate/apa_matrix_merge_CellCounts.txt", header = T, row.names = 1, stringsAsFactors = F, sep="\t")
  colnames(apaM)=sub("\\.", "_", colnames(apaM)) #replace . to _
  apaM=apaM[, cellInfo$cid] #order
  dim(apaM) #40820  3066
  head(apaM[, 1:5])
  
  # 5) load DPAU
  DPAU=read.table("/data/wangjl/scPolyA-seq2/chenxi/PBMC/DPAU/0_DPAU_2440x3066.df.txt")
  dim(DPAU) #2440 3066
  DPAU[1:3, 1:3]

  # 5B) tandem / exon switch: 作废
  sameExon=read.table("/data/wangjl/scPolyA-seq2/chenxi/PBMC/DPAU_2pA/2pAgenes_01_2_pA_sites_isSameExon.df.txt")
  head(sameExon)
  #           symbol   chr strand proximal      pPos distal      dPos isSameExon
  #AAMP         AAMP  chr2      -     exon 218269495     PA 218264129         no
  #AARS1       AARS1 chr16      -     UTR3  70252386     PA  70252297        yes
  table(sameExon$isSameExon)
  #  no  yes 
  #1373 1054
  genes.sameExon.yes=sameExon[which(sameExon$isSameExon=="yes"),]$symbol; length(genes.sameExon.yes)
  genes.sameExon.no=sameExon[which(sameExon$isSameExon=="no"),]$symbol; length(genes.sameExon.no)

  # 5C) tandem / exon switch: V3
  isTandem=read.table("/data/wangjl/scPolyA-seq2/chenxi/PBMC/DPAU_2pA/2pAgenes_01_2_pA_sites_isTandem.df.txt")
  head(isTandem, 2)                                                                                                                 
  #      symbol   chr strand proximal      pPos distal      dPos APATypeV2 isTandemV2   APATypeV3 isTandemV3
  #AAMP    AAMP  chr2      -     exon 218269495     PA 218264129   partial         no exon_switch         no
  #AARS1  AARS1 chr16      -     UTR3  70252386     PA  70252297    tandem        yes      tandem        yes
  table(isTandem$APATypeV3)
  #exon_switch      tandem     unknown 
  #        827        1218         382
  genes.tandem=isTandem[which(isTandem$APATypeV3=="tandem"),]$symbol; length(genes.tandem) #1218
  genes.exonSwitch=isTandem[which(isTandem$APATypeV3=="exon_switch"),]$symbol; length(genes.exonSwitch) #827


  # 6) load gDPAU
  gDPAU=read.table("/data/wangjl/scPolyA-seq2/chenxi/PBMC/DPAU/Matrix_01_generalDPAU.txt")
  dim(gDPAU) #6264 3066
  gDPAU[1:3, 1:3]
  
  
  # wrap this into a large R S4 data object
  source("~/PBMC/script/Tangbohu.Object.R")
  scPolyA=new("Tangbohu",
              meta.data=cellInfo,
              RNA=list(
                counts=rnaM,
                data= apply(rnaM, 2, function(x){
                  log2(x/sum(x) * 1e6 +1)
                })
              ),
              APA=list(
                apaSite=apaSite,
                counts=apaM,
                data= apply(apaM, 2, function(x){
                  log2(x/sum(x) * 1e6 +1)
                }),
                DPAU=DPAU,
                gDPAU=gDPAU
              ),
              version="v0.2"
  )
  
  class(scPolyA)
  str(scPolyA)
  scPolyA
  
  # save Rds
  saveRDS(scPolyA, "/data/wangjl/scPolyA-seq2/chenxi/PBMC/DPAU/scPolyA_dataSet.Rds")
  # scPolyA = readRDS("/data/wangjl/scPolyA-seq2/chenxi/PBMC/DPAU/scPolyA_dataSet.Rds")
}



#' Find HVG in pA usage dataset
#' 
#' #vst steps: 目的是在var~mean曲线中，不同mean值区域都能挑选var较大的基因
#' 1.使用局部多项式拟合（loess） log(variance) 和log(mean) 平滑曲线模型
#' 2.获取模型计算的值作为y=var.exp值
#' 3.截取最大之后，var.standarlized = get variance after feature standardization:
#'   (每个基因 - mean)/sd 后 取var(). 注意sd=sqrt(var.exp)
#' 按照 var.standarlized 降序排列，取前n(比如2000)个基因作为高变基因。
#'
#' @param counts pA usage dataset
#' @param nfeatures how many HVG
#' @param loess.span default 0.3 in Seurat
#' @param clip.max clip outlier
#' @param verbose output more to std output
#'
#' @return
#' @export
#'
#' @examples
Tbh.FindVariableFeatures=function(counts,
                                  nfeatures = 2000,
                                  loess.span=0.3,
                                  clip.max = 'auto',
                                  verbose = TRUE){
  ## LOESS fit y~x: log(variance) ~ log(mean)
  # 1.计算每行(变量)均值
  hvf.info <- data.frame(mean = rowMeans(x = counts, na.rm = T))
  # 计算每行(变量)方差
  hvf.info$variance = apply(counts, 1, function(x){
    var(x, na.rm = T)
  })

  
  if(verbose){
    #pdf( paste0(outputRoot, keyword, "_01_4B.HVG.pdf"), width=5.5, height =4.8)
    par(mfrow=c(1,3))
    plot(hvf.info$mean, hvf.info$variance, pch=19, cex=0.3)
    plot(log10(hvf.info$mean), hvf.info$variance, pch=19, cex=0.3)
    plot(log10(hvf.info$mean), log10(hvf.info$variance), pch=19, cex=0.3) #looks good
    #dev.off()
    par(mfrow=c(1,1))
  }
  
  # 2.通过loess拟合，计算期望方差和标准化的方差
  hvf.info$variance.expected <- 0
  hvf.info$variance.standardized <- 0
  
  #方差不能是0，不能是NA，且mean不能是NA
  not.const <- (hvf.info$variance >0) & (!is.na(hvf.info$variance)) & (!is.na(hvf.info$mean))
  print(table(not.const))
  #FALSE  TRUE 
  #   46  2394
  
  # 拟合 y~x
  fit <- loess(
    formula = log10(x = variance) ~ log10(x = mean),
    data = hvf.info[not.const, ],
    span = loess.span
  )
  
  
  # 2.获取模型给出的期望y值
  # 期望y值：使用模型计算的值
  hvf.info$variance.expected[not.const] <- 10 ^ fit$fitted
  
  # 截取极端值后，计算标准化后的方差
  if(clip.max == 'auto') {
    #则自动设置为 列数(细胞数)的开方
    clip.max <- sqrt(x = ncol(x = counts))
    message("auto set clip.max=", clip.max)
  }
  
  # 计算feature标准化( (counts - mean)/sd )后的方差，注意sd=sqrt(var)
  # 求方差前截取极大值: 
  message( sprintf("[%s] variance.standardized: Start", Sys.time() ))
  hvf.info$variance.standardized[not.const] = (function(){
    result=c()
    for(i in 1:nrow(counts)){
      if(verbose && (i %% 300==0) ){ message(Sys.time(), " | i=",i, "/", nrow(counts) ) }
      row.var=NA
      if(not.const[i]){
        # calc std: (x-xBar)/sqrt(var_expected)
        val=counts[i, ] |> unlist()
        val=val[!is.na(val)]
        row.counts.std = (val - hvf.info$mean[i]) / sqrt(hvf.info$variance.expected[i])
        # clip to a maximum
        row.counts.std[row.counts.std>clip.max]=clip.max
        row.counts.std[row.counts.std< (-clip.max) ] = -clip.max
        
        # 计算方差
        row.var=var( row.counts.std, na.rm = T )
        
        # 返回结果
        result=c(result, row.var)
      }
    }
    return(result)
  })() #2min
  message( sprintf("[%s] variance.standardized: End", Sys.time() ))
  
  #head(hvf.info)
  #              mean    variance variance.expected variance.standardized
  #AAMP     0.9815385 0.009173979       0.004581668             2.0023230
  #AARS1    0.3436254 0.138675979       0.180354643             0.7689072
  
  # order by variance.standardized DESC
  hvf.info=hvf.info[order(-hvf.info$variance.standardized),]
  
  # define vst.variable
  hvf.info$vst.variable=F
  hvf.info[1:nfeatures, ]$vst.variable=T
  
  print(table(hvf.info$vst.variable))
  
  return(hvf.info)
}


#' Plot high variable pA usage
#'
#' @param hvf.info output from Tbh.FindVariableFeatures
#' @param keywd keyword used in figure title
#'
#' @return
#' @export
#'
#' @examples
Tbh.VariableFeaturePlot=function(hvf.info, keywd="DPAU"){
  par(mfrow=c(1,2))
  plot(log10(hvf.info$mean), hvf.info$variance.standardized, pch=19, cex=0.3, 
       main=sprintf("High variable: %s\nvst manual: top %s", 
                    keywd, sum(hvf.info$vst.variable) ), 
       xlab="log10(Average pA usage)", ylab="Standard variance",
       mgp=c(2,1,0))
  points(log10(hvf.info[hvf.info$vst.variable==T,]$mean), 
         (hvf.info[hvf.info$vst.variable==T,]$variance.standardized), 
         pch=19, cex=0.3, col="red")
  #
  plot(hvf.info$mean, hvf.info$variance, pch=19, cex=0.3,
       main=sprintf("High variable: %s\nvst manual: top %s", 
                    keywd, sum(hvf.info$vst.variable) ), 
       xlab="Average pA usage", ylab="Standard variance",
       mgp=c(2,1,0))
  points(hvf.info[hvf.info$vst.variable==T,]$mean, 
         hvf.info[hvf.info$vst.variable==T,]$variance,
         pch=19, cex=0.3, col="red")
}






#' Step1: CreateSeuratObject wth DPAU matrix
#' 
#' To prepare Seurat Object for PCA to insert into.
#'
#' @param counts DPAU matrix
#' @param proj.name project name
#'
#' @return
#' @export
#'
#' @examples
Tbh.CreateSeuratObject = function(counts, proj.name="DPAU"){
  # 1. set up a Seurat Obj
  subNA=function(dat, val=0, center0=T){
    mid = max(dat, na.rm = T) +10
    dat[is.na(dat)]=mid
    if(center0){
      dat=dat-0.5
      dat[dat==mid-0.5]=val-0.5
    }else{
      dat[dat==mid]=val
    }
    dat
  }
  mat2=subNA(counts, 0.5)
  scObj <- CreateSeuratObject(counts = mat2, project = proj.name, min.cells = 1, min.features = 1)
  
  # add sample: 8 level
  scObj$sample=sapply(Cells(scObj), function(x){
    t1=strsplit(x, "_")[[1]]
    t1[2] |> as.character()
  })
  scObj$sample=factor(scObj$sample, levels = c("0hRep1", "0hRep2", 
                                               "18hRep1", "18hRep2", "18hRep3",
                                               "48hRep1", "48hRep2", "48hRep3"))
  # add time: 3
  scObj$time=sapply(Cells(scObj), function(x){
    t1=strsplit(x, "_")[[1]]
    t2=strsplit(t1[2], "h")[[1]]
    paste0(t2[1], "h")
  })
  scObj$time = factor(scObj$time, levels = c("0h", "18h", "48h"))
  print(1)
  # normalize
  scObj <- NormalizeData(scObj, normalization.method = "LogNormalize", scale.factor = 10000)
  #scObj@assays$RNA@data=scObj@assays$RNA@counts
  
  # scale
  scObj <- ScaleData(scObj, features = rownames(scObj))
  #PCA
  scObj <- RunPCA(scObj, features = rownames(scObj))
  
  return(scObj)
}
if(0){
  sc_DPAU = Tbh.CreateSeuratObject(DPAU, "DPAU")
}







#' Step2: Insert PCA from DPAU-NA matrix, into pre-build Seurat object
#'
#' Seurat object can get from Tbh.CreateSeuratObject & DPAU matrix
#'
#' @param scObj 
#' @param pca.results 
#'
#' @return
#' @export
#'
#' @examples
Tbh.InsertPCA=function(scObj, pca.results){
  if(all(rownames(pca.results$cell.embeddings) == rownames(scObj@meta.data) )){
    #
    scObj@reductions$pca@cell.embeddings = pca.results$cell.embeddings
    scObj@reductions$pca@feature.loadings = pca.results$feature.loadings
    scObj@reductions$pca@stdev = pca.results$eigenvalues$Eigenvalues
    return(scObj)
  }else{
    stop("cell id not the same in Seurat and PCA!")
  }
}
if(0){
  sc_DPAU = Tbh.InsertPCA(sc_DPAU, pca.DPAU)
}






#' Step3: Seurat process: cluster cells & UMAP
#'
#' @param scObj 
#' @param dims 
#' @param res 
#'
#' @return
#' @export
#'
#' @examples
Tbh.ClusterCells=function(scObj, dims=1:10, res=0.5){
  scObj <- FindNeighbors(scObj, dims = dims)
  scObj <- FindClusters(scObj, resolution = res)
  
  scObj <- RunUMAP(scObj, dims = dims)
  scObj
}











# Plot ----

## 1.BarPlot ====
#' Hist of pA usage
#'
#' @param pa_df input gDPAU
#' @param symbol gene_symbol
#' @param n hist bin number, default 50
#' @param col hist color
#'
#' @return plot in R base
#' @export
#'
#' @examples
Tbh.BarPlot=function(pa_df, symbol=NULL, n=50, col="purple"){
  #(0) para settings
  stopifnot(symbol %in% rownames(pa_df))
  
  #(1) get data
  arr=pa_df[symbol,]
  arr=as.numeric(arr)
  # rm NA values
  arr=arr[!is.na(arr)]
  
  #(2) plot
  hist(arr, n=n, main=sprintf("%s(n=%s)", symbol, length(arr)), mgp=c(2,1,0), 
       col=col, border = 'white', xlab="Distal pA usage in each cell", xlim=c(0,1) )
}

if(0){
  pdf(paste0(outputRoot, keyword, "_01_1.pA_usage.BarPlot.pdf"), width=4.2, height=3.5)
  Tbh.BarPlot(gDPAU, "CD47", n=50, col="red")
  dev.off()
}







## 2. boxPlot #####

#' BoxPlot for APA usage
#' 
#' v2: 适应更多分组方式
#'
#' @param symbol 
#' @param mat 
#' @param cellinfo 
#' @param group.by 
#' @param cols 
#' @param xlab 
#' @param do.sig 
#'
#' @return
#' @export
#'
#' @examples
Tbh.BoxPlot=function(symbol,
                     mat=gDPAU, #输入矩阵
                     cellinfo=cellInfo, #输入细胞信息，其中cid列要 和mat的colnanmes写法一致
                     group.by="time",
                     cols=NULL, 
                     xlab="Activation time", 
                     do.sig=FALSE){
  # get data
  dat=data.frame(
    group=cellinfo[, group.by],
    value=mat[symbol, cellinfo$cid] |> unlist()
  )
  # rm NA
  dat=dat[which(!is.na(dat$value)),]
  
  # calc avg per group
  tmp=t(sapply( split(dat$value, dat$group), function(x){
    c(mean(x), length(x), symbol)
  } )) |> as.data.frame()
  colnames(tmp)=c("AvgDpAU", "obs", "symbol")
  print(tmp)
  
  # p value
  library("ggplot2")
  library("ggsignif")
  my_comparisons=list()
  levels_arr=levels(dat$group)
  for(i in 2:length(levels_arr)){
    my_comparisons[[(i-1)]]=c(levels_arr[1], levels_arr[i])
  }
  
  # plot
  p1=ggplot(dat, aes(x=group, y=value, fill=group))+
    geom_violin(scale = "width", show.legend = F)+
    geom_boxplot(width=0.1, fill="white", outlier.alpha = 0)+
    #geom_jitter(size=0.1, color="grey", show.legend = F)+
    theme_classic(base_size = 14)+
    theme(
      axis.text.x = element_text(hjust = 1, angle = 60)
    )+
    labs(x=xlab, y="Distal pA usage", title=symbol)
  if(!is.null(cols)){
    p1=p1+scale_fill_manual( values=cols )
  }
  
  # 
  if(do.sig){
    p1=p1+geom_signif(comparisons=my_comparisons, 
                      step_increase=0.1,
                      map_signif_level = F, #T use *, F use num,
                      test=wilcox.test, 
                      size=0.5, textsize=4)
  }
  return(p1)
}
if(0){
  pdf(paste0(outputRoot, keyword, "_01_1.DPAU.time.BoxPlot-v2.pdf"), width=2.1, height = 3.3)
  Tbh.BoxPlot(symbol="CD47", cols=colorset.time, do.sig=T)
  Tbh.BoxPlot(symbol="STAT5B", cols=colorset.time, do.sig=T)
  Tbh.BoxPlot(symbol="PSMD7", cols=colorset.time, do.sig=T)
  
  Tbh.BoxPlot(symbol="NMT1", cols=colorset.time, do.sig=T)    # 3
  Tbh.BoxPlot(symbol="IL12RB1", cols=colorset.time, do.sig=T) # 2
  Tbh.BoxPlot(symbol="C4BPB", cols=colorset.time, do.sig=T)   # 2
  Tbh.BoxPlot(symbol="RFXANK", cols=colorset.time, do.sig=T) # 2 lengthen
  Tbh.BoxPlot(symbol="MED10", cols=colorset.time, do.sig=T) # S 4
  Tbh.BoxPlot(symbol="AMD1", cols=colorset.time, do.sig=T) # L 6
  dev.off()

  # check pA number
  # NOTCH1, E2F1【非2pA】 and CCNT1 
  # SMAD4 
  apaSite[which(apaSite$symbol=="SMAD4"),] |> dim()
  
  pdf(paste0(outputRoot, keyword, "_01_1.DPAU.Phase.BoxPlot.pdf"), width=2.7, height = 3.6)
  Tbh.BoxPlot(symbol="STAT5B", group.by="Phase", cols=colorset.cycle, xlab="Cell cycle", do.sig=T)
  dev.off()
  
  pdf(paste0(outputRoot, keyword, "_01_1.DPAU.clusters.BoxPlot.pdf"), width=4.7, height = 3.6)
  Tbh.BoxPlot(symbol="PSMD7", group.by="seurat_clusters", xlab="Cell cluster")
  dev.off()
  
  
  Tbh.BoxPlot(symbol="MANBA", cols=colorset.time, do.sig=T)
  Tbh.BoxPlot(symbol="C4BPB", cols=colorset.time, do.sig=T)
  Tbh.BoxPlot(symbol="STAT5B", cols=colorset.time, do.sig=T)


  
  
  # batch plot: yes 20
  pdf( paste0( outputRoot, keyword, "_01_2.avg_DPAU_time.sameExon_yes.Tbh.BoxPlot.pdf"), width = 18, height = 11)
  plots=list()
  j=0
  for(symbol in intersect(deAPA.back.slow, genes.sameExon.yes)){ #20
    j=j+1
    message(sprintf("[%s] %s", j, symbol) )
    plots[[j]] = Tbh.BoxPlot(symbol=symbol, cols=colorset.time, do.sig=T)
    #plots[[i]] = Tbh.BoxPlot(symbol=symbol, group.by = "seurat_clusters", cols=colorset.cluster, do.sig=T)
    if(j %% 42==0){
      print(patchwork::wrap_plots(plots, ncol = 7))
      plots=list()
      j=0
    }
  }
  if( 0 != length(plots) ){
    print(patchwork::wrap_plots(plots, ncol = 7))
  }
  dev.off()
  
  #
  pdf( paste0( outputRoot, keyword, "_01_2.avg_DPAU_time.sameExon_no.Tbh.BoxPlot.pdf"), width = 18, height = 22)
  plots=list()
  j=0
  for(symbol in intersect(deAPA.back.slow, genes.sameExon.no)){ #20
    j=j+1
    message(sprintf("[%s] %s", j, symbol) )
    plots[[j]] = Tbh.BoxPlot(symbol=symbol, cols=colorset.time, do.sig=T)
    #plots[[i]] = Tbh.BoxPlot(symbol=symbol, group.by = "seurat_clusters", cols=colorset.cluster, do.sig=T)
    if(j %% 42==0){
      print(patchwork::wrap_plots(plots, ncol = 7))
      plots=list()
      j=0
    }
  }
  if( 0 != length(plots) ){
    print(patchwork::wrap_plots(plots, ncol = 7))
  }
  dev.off()
}




## 2B. boxPlotKeep: only keep 0h,18h #####

#' BoxPlot for APA usage (v3: 支持自定义分组与比较)
#'
#' @param symbol       基因名
#' @param mat          表达矩阵，colnames 需与 cellinfo$cid 对应
#' @param cellinfo     细胞信息，含 cid 列和 group.by 列
#' @param group.by     分组列名，默认 "time"
#' @param keep.groups  要保留的分组（顺序决定 x 轴顺序与比较方向），
#'                     默认 NULL 表示全部保留；例如 c("0h","18h")
#' @param compare.ref  参照组（比较的对照组），默认 NULL 表示 keep.groups 第一个
#' @param compare.target 比较组向量（与参照组比较），默认 NULL 表示 keep.groups 其余所有组
#' @param cols         颜色向量
#' @param xlab         x 轴标签
#' @param do.sig       是否显示显著性
#'
#' @return ggplot 对象
#' @export
Tbh.BoxPlotKeep=function(symbol,
                     mat=gDPAU, #输入矩阵
                     cellinfo=cellInfo, #输入细胞信息，其中cid列要 和mat的colnanmes写法一致
                     group.by="time",
                      keep.groups = NULL,       # 新增：只保留这些组，如 c("0h","18h")
                      compare.ref = NULL,       # 新增：参照组，如 "0h"
                      compare.target = NULL,    # 新增：比较组，如 "18h"
                     cols=NULL, 
                     xlab="Activation time", 
                     do.sig=FALSE){
  library("ggplot2")
  library("ggsignif")

  # 1.get data
  dat=data.frame(
    group=cellinfo[, group.by],
    value=mat[symbol, cellinfo$cid] |> unlist()
  )
  # rm NA
  dat=dat[which(!is.na(dat$value)),]

  # 2. 过滤分组（只保留 keep.groups）
  if (!is.null(keep.groups)) {
    dat = dat[dat$group %in% keep.groups, ]
    # 按 keep.groups 顺序固定因子水平，保证 x 轴顺序与比较方向正确
    dat$group = factor(dat$group, levels = keep.groups)
  } else {
    # 未指定则按原有因子水平
    if (is.factor(cellinfo[, group.by])) {
      dat$group = factor(dat$group, levels = levels(cellinfo[, group.by]))
    }
  }
  
  # 3. calc avg per group
  tmp=t(sapply( split(dat$value, dat$group), function(x){
    c(mean(x), length(x), symbol)
  } )) |> as.data.frame()
  colnames(tmp)=c("AvgDpAU", "obs", "symbol")
  print(tmp)

  # 4. 构造比较列表
  my_comparisons = list()
  if (do.sig) {
    lv = levels(dat$group)
    # 参照组
    if (is.null(compare.ref)) compare.ref = lv[1]
    # 比较组
    if (is.null(compare.target)) {
      compare.target = setdiff(lv, compare.ref)
    }
    # 只保留存在的组
    compare.target = intersect(compare.target, lv)
    my_comparisons = lapply(compare.target, function(tg) c(compare.ref, tg))
  }
  
  # 5.plot
  p1=ggplot(dat, aes(x=group, y=value, fill=group))+
    geom_violin(scale = "width", show.legend = F)+
    geom_boxplot(width=0.1, fill="white", outlier.alpha = 0)+
    #geom_jitter(size=0.1, color="grey", show.legend = F)+
    theme_classic(base_size = 14)+
    theme(
      axis.text.x = element_text(hjust = 1, angle = 60)
    )+
    labs(x=xlab, y="Distal pA usage", title=symbol)
  # color
  if (!is.null(cols)) {
    # 如果 cols 是命名向量，自动按组名取色
    if (!is.null(names(cols))) {
      cols = cols[levels(dat$group)]
    }
    p1 = p1 + scale_fill_manual(values = cols)
  }
  
  # p value
  if (do.sig && length(my_comparisons) > 0) {
    p1 = p1 + geom_signif(
      comparisons = my_comparisons,
      step_increase = 0.1,
      map_signif_level = FALSE,  # T use *, F use num,
      test = wilcox.test,
      size = 0.5,
      textsize = 4
    )
  }

  # show n=obs
  n_map = setNames(as.integer(tmp$obs), rownames(tmp))
  p1 = p1 + scale_x_discrete(
    labels = function(x) paste0(x, "\n(n=", n_map[x], ")")
  )

  return(p1)
}
if(0){
  pdf(paste0(outputRoot, keyword, "_01_1.DPAU.time.BoxPlot-v2.pdf"), width=2.1, height = 3.3)
  Tbh.BoxPlot(symbol="CD47", cols=colorset.time, do.sig=T)
  # rm 48h
  Tbh.BoxPlotKeep(
    symbol         = "CD47",
    cols           = colorset.time,
    keep.groups    = c("0h", "18h"),   # 只保留这两组
    compare.ref    = "0h",              # 参照
    compare.target = "18h",             # 比较组
    do.sig         = TRUE
  )
  dev.off()

}







## 3. FindMarkers ====
wjl=FindMarkers(scObj, ident.1 = "18h", ident.2 = "0h", group.by = "time")
head(wjl)
#                 p_val avg_log2FC pct.1 pct.2     p_val_adj
#TXNIP    6.052548e-285  -3.549691 0.857 0.996 9.596316e-281
#TXN      1.045000e-282   3.675271 0.997 0.851 1.656847e-278
dim(wjl) #3046    5


# groups: treat vs normal
# normalize gRatio to (0,1)
# method 1(log, (x-min)/(max-min) ),
# method 2(original raw ratio)
# method 3: x/(x+1)

#' Compare DE APA between two groups
#'
#' @param mat DPAU matrix, in fact it's a data.frame
#' @param cid.A treat cell id in group.by column
#' @param cid.B control cell id in group.by column

#' @param cellinfo cell info data.frame
#' @param group.by split by which column in cellinfo matrix
#' @param ident.1 treat group in group.by column
#' @param ident.2 control group in group.by column

#' @param test.use default wilcox.test, you can set t.test
#' @param min.cells.group Minimum non-NA number of cells in each group
#'
#' @return a data.frame
#' @export
#'
#' @examples
#' Tbh.FindMarkers=function(dat, cid.A, cid.B)
Tbh.FindMarkers=function(mat, 
                         cid.A=NULL, cid.B=NULL,
                         
                         cellinfo=NULL,
                         group.by=NULL, 
                         ident.1=NULL, ident.2=NULL, 
                         
                         test.use = "wilcox",
                         min.cells.group = 2){
  #(0) check parameters
  stopifnot( !(test.use %in% c("wicox", "t") ) )
  
  #(1) get cell id
  if(is.null(cid.A) && is.null(cid.B)){
    # get cid from cellinfo matrix
    cid.A=rownames(cellinfo[which(cellinfo[,group.by]==ident.1),])
    cid.B=rownames(cellinfo[which(cellinfo[,group.by]==ident.2),])
  }
  message("1>Input cell number: treat(A/1):", length(cid.A), ", contrl(B/2):", length(cid.B))
  
  #(2) get DPAU subset
  message("2>input pA_usage matrix: ", nrow(mat), " ", ncol(mat) )
  mat=mat[, c(cid.A, cid.B)]
  #filter out all NA genes
  cellNumber=apply(mat, 1, function(x){ sum(!is.na(x) ) })
  # hist(cellNumber, n=100)
  mat=mat[cellNumber>0,]
  message("2>non-all NA pA_usage matrix: ", nrow(mat), " ", ncol(mat) )

  #(3) calc p for each gene
  mat=as.data.frame(mat)
  genes= rownames(mat);
  gene.ignore0=c()
  gene.ignore2=c()
  dif=NULL;
  j=0 #effective rows
  for(i in 1:length(genes)){
    gene=genes[i]
    arrA=as.numeric(mat[gene, cid.A])
    arrB=as.numeric(mat[gene, cid.B])
    # filter out NA
    arrA=arrA[!is.na(arrA)]
    arrB=arrB[!is.na(arrB)]
    # ignore if either group have no effective value
    if(length(arrA)==0 | length(arrB)==0){
      #cat('3>>>Discard(either lenght is 0):',i, ' ', gene, "\n")
      gene.ignore0=c(gene.ignore0, gene)
      next;
    }
    p=-1
    # default: each group must have at least 2 cells, to calc p value
    if(length(arrA)>=min.cells.group && length(arrB)>=min.cells.group){
      if("wilcox"==test.use){
        p=wilcox.test(arrA, arrB)$p.value;
      }else if("t"==test.use){
        if(sd(arrA)!=0 || sd(arrB)!=0){
          p=t.test(arrA, arrB)$p.value;
        }
        # else p=-1
      }
      j=j+1
    }else{
      #cat('3>>>Discard(either lenght is less than ',min.cells.group,'):',i, ' ', gene, "\n")
      gene.ignore2=c(gene.ignore2, gene)
      next;
    }
    dif=rbind(dif, data.frame(
      #gene=gene,
      nA=length(arrA), nB=length(arrB),
      meanA=mean(arrA),meanB=mean(arrB),
      sdA=sd(arrA),sdB=sd(arrB),
      p_val=p,
      gene=gene
    ))
  }
  message("3>>>total output rows: ",nrow(dif), ", calc p:", j, ", ignore:", i-j)
  
  #(4) rm p=NA rows?
  #wilcox.test(c(1,1,1,1), c(0,0))$p.value #0.05, this maybe meaningful!?
  #t.test(c(1,1,1,1), c(0,0))$p.value #Error
  message("4>NA in p_val:")
  print(table(is.na(dif$p_val)))

  # rm p=-1 rows
  dif=dif[which(dif$p_val >= 0),]

  #(5) add more statistics
  rownames(dif)=dif$gene
  #df$cvA=df$sdA / df$meanA
  #df$cvB=df$sdB / df$meanB
  dif$p_val_adj=p.adjust(dif$p_val, method ='fdr')
  dif=dif[order(dif$p_val_adj),]
  dif$fc=dif$meanA / dif$meanB
  dif$delta=dif$meanA - dif$meanB
  message("ignored genes(either 0): ", gene.ignore0 |> jsonlite::toJSON() )
  message("ignored genes(either less than min.cells.group): ", gene.ignore2 |> jsonlite::toJSON() )
  #
  return(dif)
}

if(0){
  # demo 1: input group and ident
  de.18hvs0h=Tbh.FindMarkers(DPAU, cellinfo=cellInfo, group.by = "time", ident.1="18h", ident.2="0h")
  de.48hvs0h=Tbh.FindMarkers(DPAU, cellinfo=cellInfo, group.by = "time", ident.1="48h", ident.2="0h")
  de.48hvs18h=Tbh.FindMarkers(DPAU, cellinfo=cellInfo, group.by = "time", ident.1="48h", ident.2="18h")
  table(cellInfo$time)
  
  # demo 2: input cell id of each group
  cid.0h=cellInfo[which(cellInfo$time=="0h"),]$cid
  cid.18h=cellInfo[which(cellInfo$time=="18h"),]$cid
  cid.48h=cellInfo[which(cellInfo$time=="48h"),]$cid
  #
  de.18hvs0hB=Tbh.FindMarkers(DPAU, cid.A = cid.18h, cid.B=cid.0h)
  de.48hvs0hB=Tbh.FindMarkers(DPAU, cid.A = cid.48h, cid.B=cid.0h)
  de.48hvs18hB=Tbh.FindMarkers(DPAU, cid.A = cid.48h, cid.B=cid.18h)
  
  # save
  write.table(de.18hvs0h, paste0(outputRoot, keyword, "_02_1.DE_APA.DPAU.18hVS0h.df.txt"), quote = F)
  write.table(de.48hvs0h, paste0(outputRoot, keyword, "_02_1.DE_APA.DPAU.48hVS0h.df.txt"), quote = F)
  write.table(de.48hvs18h, paste0(outputRoot, keyword, "_02_1.DE_APA.DPAU.48hVS18h.df.txt"), quote = F)
  
  #
  table(de.18hvs0hB$p_val_adj<0.05, abs(de.18hvs0hB$delta)>0.3 )
  
  table(de.18hvs0hB$p_val_adj<0.05)
  table(de.18hvs0hB$p_val_adj<0.05, de.18hvs0hB$delta>0 )
  
  
  hist(de.18hvs0hB$delta, n=100)
  hist(de.48hvs0hB$delta, n=100)
  #
  hist(de.18hvs0hB$p_val_adj, n=100)
  hist(de.48hvs0hB$p_val_adj, n=100)
  hist(de.48hvs18hB$p_val_adj, n=100)
}



# ident.1="18h", ident.2="0h"
wjl=Tbh.FindMarkers(DPAU, cellinfo=cellInfo, group.by = "time", ident.1="18h", ident.2="0h")
head(wjl)
#                nA  nB     meanA       meanB        sdA        sdB        p_val           gene    p_val_adj         fc       delta
#RNF220         667 734 0.3620690 0.050365428 0.35993727 0.16010441 3.472234e-81         RNF220 7.645859e-78  7.1888401  0.31170358
#WDR74          603 129 0.9978820 0.502117192 0.03006467 0.48975148 1.089146e-74          WDR74 1.199149e-71  1.9873487  0.49576476

#p_val	avg_logFC	               pct.1	pct.2	  p_val_adj	cluster	gene
#output:
#   p_val, mean, sd, fc, delta,  pct.1, pct.2,  p_val_adj, cluster, gene
#
Tbh.FindAllMarkers=function(mat, 
                            cellinfo=NULL,
                            group.by=NULL, 

                            test.use = "wilcox",
                            p.adjust.method="fdr",
                            min.cells.group = 2){
  #(0) check parameters
  stopifnot( !(test.use %in% c("wicox", "t") ) )
  
  #(1) get factor
  if("factor" == class(cellinfo[, group.by])){
    group.names=levels( cellinfo[, group.by])
    
  }else{
    group.names=unique( cellinfo[, group.by])
  }
  print(table(cellinfo[, group.by]))
  
  #(2) iter
  results=NULL;
  for(group.name in group.names){
    message("===> iteration for cluster: ", group.name )
    #1) get cell id
    cid.A=rownames(cellinfo[which(cellinfo[,group.by]==group.name),])
    cid.B=setdiff( rownames(cellinfo), cid.A)
    
    #2) get total of each
    total.A=length(cid.A)
    total.B=length(cid.B)
    
    #)3 call Tbh.FindMarkers
    markers = Tbh.FindMarkers(mat, cellinfo=cellinfo, group.by = group.by, 
                              cid.A=cid.A, cid.B=cid.B, 
                              test.use = test.use, min.cells.group=min.cells.group)
    
    #4) get data
    dat.get=data.frame(
      p_val=markers$p_val,
      mean=markers$meanA,
      sd=markers$sdA,
      delta=markers$delta,
      
      pct.1=markers$nA/total.A,
      pct.2=markers$nB/total.B,
      p_val_adj=1,
      cluster=group.name,
      gene=markers$gene
    )
    results=rbind(results, dat.get)
  }
  results$p_val_adj=p.adjust(results$p_val, method = p.adjust.method)
  return(results)
}

if(0){
apa.markers=Tbh.FindAllMarkers(DPAU, cellinfo = cellInfo, group.by = 'time')
#
dim(apa.markers) # 6948    9
head(apa.markers)
#          p_val       mean         sd       delta     pct.1     pct.2    p_val_adj cluster   gene
#1 1.295354e-102 0.50211719 0.48975148 -0.49325257 0.1681877 0.4436712 8.979396e-99      0h  WDR74
#2  1.816513e-45 0.85838313 0.29716488  0.18588456 0.7379400 0.6302740 8.394711e-43      0h LAPTM5
#3  3.004983e-45 0.03682620 0.13952810 -0.43377064 0.2385919 0.3497173 1.301909e-42      0h  KCNQ5


Tbh.DotPlot(DpA.df = DPAU, features = unique(c(
  apa.markers %>% filter(p_val_adj<0.05 & abs(delta) >0.3 ) %>% 
    group_by(cluster) %>% top_n(20, wt=abs(delta)) %>% pull(gene)
)), cellinfo = cellInfo, group.by = "time", scale = F)

apa.markers.DE=apa.markers %>% filter(p_val_adj<0.05 & abs(delta) >0.3 )
dim(apa.markers.DE) #412
length(apa.markers.DE$gene |> unique() ) #304
apa.markers.DE %>% pull(gene) %>% unique() %>% jsonlite::toJSON()
}


#' Hist plot of pA usage at 2 time point
#' 
#' draw 2 hist in a row: hist delta, hist on each condition;
#'
#' @param results output from Tbh.FindMarkers
#' @param legend_label labels for treat vs control
#' @param cols colors for treat vs control
#' @param ylim y range
#' @param main fig title
#'
#' @return plot in R base
#' @export
#'
#' @examples
Tbh.Hist2Condition=function(results,
          legend_label=c("18h", "0h"), 
          cols=c("#FFA50088", "#FF149388"),
          ylim=c(0, 170), main=NULL){
  if(is.null(main)){
    main=sprintf("%s vs %s", legend_label[1],legend_label[2])
  }
  # add alpha 88 to colors
  cols=as.character(cols)
  for(i in 1:length(cols) ){
    if( nchar(cols[i])==7 ){
      cols[i]=paste0(cols[i], "88")
    }
  }
  
  # plot
  par(mfrow=c(1,2))
  
  # plot1: hist delta
  hist(results$delta, n=50, main=main, #col="cyan", 
       xlab="Delta DPAU", mgp=c(2,1,0))
  abline(v=0, lty=2, col="red", lwd=2)
  
  # plot2: hist each
  hist(results$meanB, n=50, ylim=ylim,
       main=main, col=cols[2], xlab="Average distal pA usage", mgp=c(2,1,0))
  hist(results$meanA, n=50, col=cols[1], add=T)
  legend("topleft", legend = rev(legend_label), fill=rev(cols), bty="n")
}
if(0){
  # 18 vs 0
  pdf(paste0(outputRoot, keyword, "_02_2.DPAU.18h_vs_0h.Hist.pdf"), width=8, height = 3.5)
  Tbh.Hist2Condition(de.18hvs0h, cols = colorset.time[c(2,1)], main="DPAU | all 2pA genes")
  Tbh.Hist2Condition(de.18hvs0h[which(rownames(de.18hvs0h) %in% rownames(subset(sameExon, isSameExon=="yes")) ),], 
            cols = colorset.time[c(2,1)], main="DPAU | sameExon:yes")
  Tbh.Hist2Condition(de.18hvs0h[which(rownames(de.18hvs0h) %in% rownames(subset(sameExon, isSameExon=="no")) ),], 
            cols = colorset.time[c(2,1)], main="DPAU | sameExon:no")
  dev.off()
  
  # 48 vs 0
  pdf(paste0(outputRoot, keyword, "_02_2.DPAU.48h_vs_0h.Hist.pdf"), width=8, height = 3.5)
  Tbh.Hist2Condition(de.48hvs0h, cols = colorset.time[c(3,1)], main="DPAU | all 2pA genes", legend_label=c("48h", "0h"))
  Tbh.Hist2Condition(de.48hvs0h[which(rownames(de.48hvs0h) %in% rownames(subset(sameExon, isSameExon=="yes")) ),], 
            cols = colorset.time[c(3,1)], main="DPAU | sameExon:yes", legend_label=c("48h", "0h"))
  Tbh.Hist2Condition(de.48hvs0h[which(rownames(de.48hvs0h) %in% rownames(subset(sameExon, isSameExon=="no")) ),], 
            cols = colorset.time[c(3,1)], main="DPAU | sameExon:no", legend_label=c("48h", "0h"))
  dev.off()
  
  # 48 vs 18
  pdf(paste0(outputRoot, keyword, "_02_2.DPAU.48h_vs_18h.Hist.pdf"), width=8, height = 3.5)
  Tbh.Hist2Condition(de.48hvs18h, cols = colorset.time[c(3,2)], main="DPAU | all 2pA genes", legend_label=c("48h", "18h"))
  Tbh.Hist2Condition(de.48hvs18h[which(rownames(de.48hvs0h) %in% rownames(subset(sameExon, isSameExon=="yes")) ),], 
            cols = colorset.time[c(3,2)], main="DPAU | sameExon:yes", legend_label=c("48h", "18h"))
  Tbh.Hist2Condition(de.48hvs18h[which(rownames(de.48hvs0h) %in% rownames(subset(sameExon, isSameExon=="no")) ),], 
            cols = colorset.time[c(3,2)], main="DPAU | sameExon:no", legend_label=c("48h", "18h"))
  dev.off()
}







#' Scatter for each gene after two group comparison on pA usage.
#'
#' @param dif output from Tbh.FindMarkers
#' @param dimA on x axis, as treat
#' @param dimB on y axis, as control
#' @param title figure title
#' @param delta_shreshold delta shreshold, must be non-negative
#' @param p_val_shreshold p value shreshold, must be positive, and less than 1
#' @param keyword used on axis label, combined with dimA or dimB
#'
#' @return
#' @export
#'
#' @examples
Tbh.ScatterPlot = function(dif, 
                           dimA="18h", dimB="0h", title="DPAU", 
                           delta_shreshold=0.3, 
                           p_val_shreshold=0.05,
                           keyword="DPAU"){
  #(0) para settings
  stopifnot(delta_shreshold>=0)
  #
  stopifnot(p_val_shreshold>0 & p_val_shreshold<1)
  if(p_val_shreshold>0.05){
    warning("p_val_shreshold>0.05, please check this setting again!", immediate. = T)
  }
  
  
  #(1) set threshold according p value and delta
  message("1> shreshold: p_val_adj<", p_val_shreshold, ", abs(delta)>", delta_shreshold)
  dif$threshold="ns"
  dif[which(dif$p_val_adj<p_val_shreshold & dif$delta>delta_shreshold), ]$threshold="lengthen"
  dif[which(dif$p_val_adj<p_val_shreshold & dif$delta<(-1* delta_shreshold) ), ]$threshold="shorten"
  tb2=table(dif$threshold); 
  print(tb2)
  #lengthen       ns  shorten 
  #     377     5527      154
  #(2) plot scatter
  library(ggplot2)
  p0=ggplot(dif, aes(x=meanA, y=meanB, color=threshold))+geom_point(size=0.3)+
    scale_color_manual('DE APA', 
                       breaks = table(dif$threshold) |> names(),
                       labels= paste0(table(dif$threshold) |> names(),
                                      '(',
                                      table(dif$threshold) |> as.numeric(),
                                      ")"),
                       values = c('firebrick', 'grey', 'navy'))+
    labs(title=title, x=paste0(keyword, " at ", dimA), y=paste0(keyword, " at ", dimB) )+
    theme_classic(base_size = 12)+
    theme(
      axis.text = element_text(size=10, face = "bold"),
    )+
    guides(color=guide_legend(override.aes = list(size=3, alpha=1)))
  
  #(3) barplot
  dat=(as.data.frame(tb2)) [c(3,1),]
  message("3> data for barplot:")
  print(dat)
  dat$Var1=factor(dat$Var1, levels = c( "shorten", "lengthen"))
  pBar=ggplot(dat, aes(Var1, Freq, fill=Var1))+geom_col(show.legend = F, width = 0.5)+
    theme_void()+labs(x="", y="")+
    scale_fill_manual(values = c("navy", "firebrick"), breaks = c("shorten", "lengthen"))
  #(4) output fig
  library(grid)
  vp <- viewport(width = 0.08, height = 0.25, 
                 x = 0.5, y = 0.18,just=c("left","bottom"))
  print(p0); print(pBar,vp=vp)
}
if(0){
  # 18 vs 0
  pdf(paste0(outputRoot, keyword, "_02_3.gDPAU.18h_vs_0h.ScatterPlot.pdf"), width=4, height = 2.7)
  Tbh.ScatterPlot(de.18hvs0h, dimA="18h", dimB="0h", title="DPAU|all 2pA genes")
  Tbh.ScatterPlot(de.18hvs0h[which(rownames(de.18hvs0h) %in% rownames(subset(sameExon, isSameExon=="yes")) ),], 
                  dimA="18h", dimB="0h", title="DPAU|sameExon:yes")
  Tbh.ScatterPlot(de.18hvs0h[which(rownames(de.18hvs0h) %in% rownames(subset(sameExon, isSameExon=="no")) ),], 
                  dimA="18h", dimB="0h", title="DPAU|sameExon:no")
  dev.off()
  
  # 48 vs 0
  pdf(paste0(outputRoot, keyword, "_02_3.gDPAU.48h_vs_0h.ScatterPlot.pdf"), width=4, height = 2.7)
  Tbh.ScatterPlot(de.48hvs0h, dimA="48h", dimB="0h", title="DPAU|all 2pA genes")
  Tbh.ScatterPlot(de.48hvs0h[which(rownames(de.48hvs0h) %in% rownames(subset(sameExon, isSameExon=="yes")) ),], 
                  dimA="48h", dimB="0h", title="DPAU|sameExon:yes")
  Tbh.ScatterPlot(de.48hvs0h[which(rownames(de.48hvs0h) %in% rownames(subset(sameExon, isSameExon=="no")) ),], 
                  dimA="48h", dimB="0h", title="DPAU|sameExon:no")
  dev.off()
  
  # 48 vs 18
  pdf(paste0(outputRoot, keyword, "_02_3.gDPAU.48h_vs_18h.ScatterPlot.pdf"), width=4, height = 2.7)
  Tbh.ScatterPlot(de.48hvs18h, dimA="48h", dimB="18h", title="DPAU|all 2pA genes")
  Tbh.ScatterPlot(de.48hvs18h[which(rownames(de.48hvs18h) %in% rownames(subset(sameExon, isSameExon=="yes")) ),], 
                  dimA="48h", dimB="18h", title="DPAU|sameExon:yes")
  Tbh.ScatterPlot(de.48hvs18h[which(rownames(de.48hvs18h) %in% rownames(subset(sameExon, isSameExon=="no")) ),], 
                  dimA="48h", dimB="18h", title="DPAU|sameExon:no")
  dev.off()
}






#' Classical VolcanoPlot for DE APA
#' 
#' @version v0.2 add more para to set: fig title, x axis label
#' @version v0.3 adapt for DE APA
#'
#' @param dif a data frame output from Tbh.FindMarkers, with 3 column: gene, delta, p_val_adj
#' @param delta_shreshold delta shreshold
#' @param p_val_shreshold p value shreshold
#' @param label.symbols label dots on the plot, default NULL
#' @param label.max label how many dots, default max=30
#' @param cols colors for dots: sig-down(blue), sig-up(red)
#' @param title title of the fig, default ""
#' @param title.base first part of title, default "DEG", then :
#' @param xlab x axis label, default NULL
#' @param verbose whether show more info, default F
#'
#' @return ggplot obj
#' @export
#'
#' @examples
Tbh.VolcanoPlot=function(dif, 
                         delta_shreshold=0.3, 
                         p_val_shreshold=0.05, 
                         label.symbols=NULL, label.max=30,
                         cols=c("#497aa2", "#ae3137"), 
                         title="", title.base="DEG", 
                         legend.title='DE APA',
                         xlab="Delta distal pA usage",
                         verbose=F){
  # (0) para settings
  if( all( !c("delta", "p_val_adj", "gene") %in% colnames(dif) )){
    stop("Colnames must include: delta, p_val_adj, gene")
  }
  rownames(dif)=dif$gene
  #
  stopifnot(delta_shreshold>=0)
  #
  stopifnot(p_val_shreshold>0 & p_val_shreshold<1)
  if(p_val_shreshold>0.05){
    warning("p_val_shreshold>0.05, please check this setting again!", immediate. = T)
  }
  
  # (1) define up and down according p value and delta
  message("1> DE APA shreshold: p_val_adj<", p_val_shreshold, ", abs(delta)>", delta_shreshold)
  message("1> input data: ", nrow(dif), " ", ncol(dif))
  dif$threshold="ns"
  dif[which(dif$p_val_adj<p_val_shreshold & dif$delta>delta_shreshold), ]$threshold="lengthen"
  dif[which(dif$p_val_adj<p_val_shreshold & dif$delta<(-1* delta_shreshold) ), ]$threshold="shorten"
  tb2=table(dif$threshold); 
  print(tb2)
  #lengthen       ns  shorten 
  #      17     2166       81
  
  # (2) plot volcano
  library(ggplot2)
  g1 = ggplot(data=dif, aes(x=delta, y=-log10(p_val_adj), color=threshold)) +
    geom_point(alpha=0.8, size=0.8) +
    geom_vline(xintercept = c(-1*delta_shreshold, delta_shreshold), linetype=2, color="grey")+
    geom_hline(yintercept = -log10(p_val_shreshold), linetype=2, color="grey")+
    labs(title= ifelse(""==title, "", paste(title.base,":", title)))+
    xlab(ifelse(is.null(xlab), bquote(Log[2]*FoldChange), xlab) )+
    ylab(bquote(-Log[10]*italic(P.adj)) )+
    theme_classic(base_size = 14) +
    theme(legend.box = "horizontal",
          legend.position="top",
          legend.spacing.x = unit(0, 'pt'),
          legend.text = element_text( margin = margin(r = 2) ),
          legend.margin=margin(b= -10, unit = "pt"),
          plot.title = element_text(hjust = 0.5, size=10)
    ) +
    scale_color_manual(name=legend.title,
                       breaks = rev(names(tb2)),
                       labels= paste0( rev(names(tb2)),
                                       '(',
                                       rev(as.numeric(tb2)),
                                       ")"),
                       values = c(cols[1], 'grey', cols[2]) )+
    #values = c('firebrick', 'grey', 'navy'))+
    
    #scale_color_manual('',labels=c(paste0("shorten(",tb2[[1]],')'),'ns',
    #                               paste0("lengthen(",tb2[[3]],')' )),
    #                   values=c(cols[1], "grey", cols[2]) )+
    guides(color=guide_legend(override.aes = list(size=3, alpha=1)));
  
  # (3) get label gene list
  if(is.null(label.symbols)){
    dif.sig=dif[which(dif$threshold != "ns" ), ]
    len=nrow(dif.sig)
    if(len<=label.max){
      label.symbols=rownames(dif.sig)
    }else{
      dif.sig=dif.sig[order(dif.sig$delta), ]
      label.symbols= c(rownames(dif.sig)[ c(1:(label.max/2), (len-label.max/2):len) ])
    }
  }
  dd_text = dif[label.symbols, ]
  message("3> genes to be added on fig: ", nrow(dd_text))
  if(verbose){ print((dd_text)) }
  
  # (4) add text on fig
  library(ggrepel)
  g1 + geom_text_repel(data=dd_text,
                       aes(x=delta, y=-log10(p_val_adj), label=row.names(dd_text)),
                       #size=2.5, 
                       colour="black",alpha=1)
}

if(0){
  # 18 vs 0
  pdf(paste0(outputRoot, keyword, "_02_3.gDPAU.18h_vs_0h.VolcanoPlot.pdf"), width=6.8, height = 5.8)
  Tbh.VolcanoPlot(de.18hvs0h, title="18h vs 0h | All 2pA genes", label.max = 50, title.base="DE APA")
  Tbh.VolcanoPlot(de.18hvs0h[which(rownames(de.18hvs0h) %in% rownames(subset(sameExon, isSameExon=="yes")) ),], 
                  title="18h vs 0h | sameExon:yes", label.max = 50, title.base="DE APA")
  Tbh.VolcanoPlot(de.18hvs0h[which(rownames(de.18hvs0h) %in% rownames(subset(sameExon, isSameExon=="no")) ),], 
                  title="18h vs 0h | sameExon:no", label.max = 50, title.base="DE APA")
  dev.off()
  
  # 48 vs 0
  pdf(paste0(outputRoot, keyword, "_02_3.gDPAU.48h_vs_0h.VolcanoPlot.pdf"), width=6.8, height = 5.8)
  Tbh.VolcanoPlot(de.48hvs0h, title="48h vs 0h | All 2pA genes", label.max = 50, title.base="DE APA")
  Tbh.VolcanoPlot(de.48hvs0h[which(rownames(de.48hvs0h) %in% rownames(subset(sameExon, isSameExon=="yes")) ),], 
                  title="48h vs 0h | sameExon:yes", label.max = 50, title.base="DE APA")
  Tbh.VolcanoPlot(de.48hvs0h[which(rownames(de.48hvs0h) %in% rownames(subset(sameExon, isSameExon=="no")) ),], 
                  title="48h vs 0h | sameExon:no", label.max = 50, title.base="DE APA")
  dev.off()
  
  # 48 vs 18
  pdf(paste0(outputRoot, keyword, "_02_3.gDPAU.48h_vs_18h.VolcanoPlot.pdf"), width=6.8, height = 5.8)
  Tbh.VolcanoPlot(de.48hvs18h, title="48h vs 18h | All 2pA genes", label.max = 50, title.base="DE APA")
  Tbh.VolcanoPlot(de.48hvs18h[which(rownames(de.48hvs18h) %in% rownames(subset(sameExon, isSameExon=="yes")) ),], 
                  title="48h vs 18h | sameExon:yes", label.max = 50, title.base="DE APA")
  Tbh.VolcanoPlot(de.48hvs18h[which(rownames(de.48hvs18h) %in% rownames(subset(sameExon, isSameExon=="no")) ),], 
                  title="48h vs 18h | sameExon:no", label.max = 50, title.base="DE APA")
  dev.off()
}








#' UpSetR plot and dataset
#'
#' @param dat.18h_0h output from Tbh.FindMarkers
#' @param dat.48h_0h 
#' @param dat.48h_18h 
#'
#' @return list(plot, intersect list)
#' @export
#'
#' @examples
Tbh.UpSetPlot=function(dat.18h_0h, dat.48h_0h, dat.48h_18h,
                       p_val_threshold=0.05,
                       delta_threshold=0.3){
  #(0) para settings
  #install.packages("UpSetR")
  stopifnot(delta_threshold>=0)
  #
  stopifnot(p_val_threshold>0 & p_val_threshold<1)
  if(p_val_threshold>0.05){
    warning("p_val_threshold>0.05, please check this setting again!", immediate. = T)
  }
  
  #(1) inner function
  getDEAPA=function(dat){
    dat=dat[which(dat$p_val_adj < p_val_threshold & abs(dat$delta) > delta_threshold ),]
    rownames(dat)
  }
  
  #(2) prep input of UpSetR
  library(RColorBrewer)
  listinput <- list(
    h18_vs_0 = getDEAPA(dat.18h_0h), 
    h48_vs_0 = getDEAPA(dat.48h_0h), 
    h48_vs_18 = getDEAPA(dat.48h_18h)
  )
  #(3) plot
  library("UpSetR")
  result.upset=upset(fromList(listinput), order.by = "freq",
                     point.size=3,
                     line.size=1,
                     
                     main.bar.color = '#3C5488',
                     matrix.color="black",
                     mb.ratio = c(0.6, 0.4),
                     number.angles = 30,
                     #mainbar.y.label="Number of overlap genes",
                     
                     #sets.bar.color=brewer.pal(3,"Set3"),
                     sets.bar.color=colors.cluster,
                     text.scale=c(1.5, 1.5, 1.5, 1.5, 1.5, 1.5), 
  )
  return( list( result.upset,  listinput) )
}
if(0){
  # call function, output list with 2 elements
  colors.cluster = c('#E64B35','#4DBBD5','#3C5488')
  result.list = Tbh.UpSetPlot(de.18hvs0h, de.48hvs0h, de.48hvs18h)
  
  # 1.plot
  pdf(paste0(outputRoot, keyword, "_02_4.DPAU.time.UpSetR.pdf"), width=4.5, height = 5.6)
  print(result.list[[1]])
  grid::grid.text("DPAU | all 2pA genes",x = 0.65, y=0.98, gp=gpar(fontsize=12))
  dev.off()
  
  # 2.GO
  listinput=result.list[[2]]
  str(listinput)
  # get genelist in each overlapping region for GO
  intersect(listinput[['h18_vs_0']], listinput[['h48_vs_0']]) |> 
    #length() |>
    jsonlite::toJSON()
  
  intersect(listinput[['h18_vs_0']], listinput[['h48_vs_18']]) |> 
    #length() |>
    jsonlite::toJSON()
  
  intersect(listinput[['h48_vs_0']], listinput[['h48_vs_18']]) |> 
    #length() |>
    jsonlite::toJSON()
  
  Reduce(setdiff, list(listinput[['h18_vs_0']], listinput[['h48_vs_0']], listinput[['h48_vs_18']] ) ) |>
    #length() |>
    jsonlite::toJSON()
  
  Reduce(intersect, list(listinput[['h18_vs_0']], listinput[['h48_vs_0']], listinput[['h48_vs_18']] ) ) |>
    jsonlite::toJSON()
  
  #
  setdiff( intersect(listinput[['h48_vs_0']], listinput[['h48_vs_18']]),   listinput[['h18_vs_0']] ) |> 
    #length() |>
    jsonlite::toJSON()
}







# barplot up and down
Tbh.BarPlot_UpDown=function(dat.18h_0h,
                            dat.48h_0h,
                            dat.48h_18h,
                            delta_threshold=0.3, p_val_threshold=0.05,
                            vjust.up=-0.3, vjust.down=1.2,
                            title="DPAU | time"){
  #(0) para settings
  #install.packages("UpSetR")
  stopifnot(delta_threshold>=0)
  #
  stopifnot(p_val_threshold>0 & p_val_threshold<1)
  if(p_val_threshold>0.05){
    warning("p_val_threshold>0.05, please check this setting again!", immediate. = T)
  }
  
  #(1) get gene number in up and down: delta
  getDEAPA_up_down=function(dat, rowname=""){
    #dat=DPAU.48h_18h
    dat=dat[which(dat$p_val_adj<p_val_threshold & abs(dat$delta)>delta_threshold ),]
    up=nrow(dat[which(dat$delta>0),])
    down=nrow(dat[which(dat$delta<0),])
    data.frame(up=up, down=down, row.names = rowname)
  }
  
  #(2)call function
  dif = NULL;
  dif = rbind( dif, getDEAPA_up_down(dat.18h_0h, rowname = "h18_0"))
  dif = rbind( dif, getDEAPA_up_down(dat.48h_0h, rowname = "h48_0"))
  dif = rbind( dif, getDEAPA_up_down(dat.48h_18h, rowname = "h48_18"))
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
    scale_fill_manual(name="APA Change", values = c("#ae3137", "#497aa2"),
                      breaks = c("up", "down"),
                      labels = c("lengthen", "shorten"),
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
  pdf(paste0(outputRoot, keyword, "_02_5.DPAU.time.UpDown.barplot.pdf"), width=2.8, height = 3.3)
  Tbh.BarPlot_UpDown(de.18hvs0h, de.48hvs0h, de.48hvs18h, title="DPAU | all 2pA genes")
  Tbh.BarPlot_UpDown(de.18hvs0h[genes.sameExon.yes, ], de.48hvs0h[genes.sameExon.yes, ], de.48hvs18h[genes.sameExon.yes,], 
                     title="DPAU | sameExon:yes")
  Tbh.BarPlot_UpDown(de.18hvs0h[genes.sameExon.no, ], de.48hvs0h[genes.sameExon.no, ], de.48hvs18h[genes.sameExon.no,], 
                     title="DPAU | sameExon:no")
  dev.off()
}
#








#' APA density plot of a given geneset under group.by, with ks test p values
#'
#'
#' @param APA.mat APA matrix, like gDPAU
#' @param group.by like time
#' @param cellinfo meta.data in Seurat
#' @param geneset gene list
#' @param cols colors, must equal length as group.by unique values
#' @param max.y bottom panel: ylim max
#' @param xlab top panel: xlab
#' @param ylab top panel: ylab
#' @param title main for both fig
#' @param bw bottom panel: band width
#'
#' @return  plot 2 figure using base R; return list of APA value by group.by, if left value provided
#' @export
#'
#' @examples
Tbh.DensityPlot=function(APA.mat=gDPAU,
                         group.by="time", 
                         cellinfo=NULL,
                         geneset=NULL,
                         cols=c("#FFA500", "#FF1493", "#4876FF"),
                         bw=0.02,
                         max.y=12,
                         xlab="gDPAU", 
                         ylab="Cumulative fraction",
                         title="All genes"){
  # params
  #1)
  if(is.null(cellinfo)){
    stop("cellinfo is null!")
  }
  #2)
  if(! group.by %in% colnames(cellinfo)){
    stop(group.by, " not in cellinfo")
  }
  clazz=unique(cellinfo[, group.by])
  message(">>group.by: ", group.by, ", level: ", length(clazz))
  #3)
  if(is.null(geneset)){
    geneset=rownames(APA.mat)
  }
  message(">>geneset size:", length(geneset))
  
  #(1) get cid of each group
  cid_list = lapply( split(cellinfo, cellinfo[, group.by]), function(x){
    x$cid
  })
  
  #(2) sub set APA matrix by geneset in each group, return is APA array of each gene in this set
  dat.APA=lapply(names(cid_list), function(x){
    tmp=APA.mat[geneset, cid_list[[x]] ]
    tmp=unlist(tmp)
    tmp[!is.na(tmp)]
  })
  #(3) calc ks.test only when group has 2 uniq values
  if( 2 == length(clazz) ){
    rs.test=ks.test(dat.APA[[1]], dat.APA[[2]])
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
       main= paste0(title, "\nn=", length(geneset)),
       mgp=c(2,0.6,0),
       xlab=xlab,
       ylab=ylab)
  abline(v=0.5, col="grey", lty=2)
  abline(h=0.5, col="grey", lty=2)
  for(i in 1:length(clazz) ){
    group.val = clazz[i]
    val=ecdf(dat.APA[[group.val]])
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
       main=paste0(title, "\nn=", length(geneset)))
  for(i in 1:length(clazz) ){
    group.val = clazz[i]
    message(">>density for i=",i, ", group.val=", group.val)
    val=dat.APA[[group.val]]
    lines(density(val, bw=bw), lwd=1, col=cols[i])
  }
  par(oldPar) 
  
  #(6) 返回数据: 按分组的APA值
  return(invisible(dat.APA)) #没有左值时隐藏返回值
}
#
if(0){
  pdf(paste0(outputRoot, "_02_8.gDPAU.time.DensityPlot.pdf"), width=3.4, height = 4*2)
  # all APA genes
  Tbh.DensityPlot(APA.mat=gDPAU, group.by="time", cellinfo = cellInfo, title="All multi-pA genes")
  # 3 APA gene clusters
  Tbh.DensityPlot(APA.mat=gDPAU, group.by="time", cellinfo = cellInfo, 
                  geneset = c(gene.cluster1, gene.cluster2, gene.cluster3), title="Gene cluster 1-3")
  # each gene cluster
  Tbh.DensityPlot(APA.mat=gDPAU, group.by="time", cellinfo = cellInfo, geneset =gene.cluster1, title="Gene cluster 1")
  Tbh.DensityPlot(APA.mat=gDPAU, group.by="time", cellinfo = cellInfo, geneset =gene.cluster2, title="Gene cluster 2")
  Tbh.DensityPlot(APA.mat=gDPAU, group.by="time", cellinfo = cellInfo, geneset =gene.cluster3, title="Gene cluster 3")
  dev.off()
}









colors.cluster=c("#E64B35", "#4DBBD5", "#3C5488")

#' 按分组，求给定基因的avg apa。x is 分组； y is geneset的 avg APA
#'
#' @param APA.mat APA matrix, like gDPAU
#' @param group.by on axis, like seurat_cluster
#' @param cellinfo meta.data of Seurat
#' @param geneset.list geneset list，提供三个 DE APA geneset list
#' @param cols color set for each gene set
#' @param xlab x label
#' @param ylab y label
#' @param title main
#'
#' @return
#' @export
#'
#' @examples
Tbh.AvgLinePlot=function(APA.mat=gDPAU,
                         group.by="seurat_clusters", #按细胞分组，求每个位置的三个gene set的均值
                         cellinfo=NULL,
                         geneset.list=NULL, #list()三个APA gene cluster
                         cols=c("#E64B35", "#4DBBD5", "#3C5488"),
                         xlab="Cell Cluster", 
                         ylab="Average gDPAU",
                         title=""){
  # params
  #1)
  if(is.null(cellinfo)){
    stop("cellinfo is null!")
  }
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
    x$cid
  })
  
  #(2) sub set APA matrix by geneset in each group, return is APA matrix
  dat.plot=sapply(names(cid.group), function(x){
    #x is cluster 0
    cids =  cid.group[[x]]
    sapply( names(geneset.list), function(y){
      # y is geneset names
      geneset = geneset.list[[y]]
      tmp = APA.mat[geneset, cids]
      mean(unlist(tmp), na.rm = T)
    })
  }) |> t() |> data.frame()

  #(3) plot
  plot(NULL, xlim=c(0, length(clazz)-1), ylim=c(0, 1),
      mgp=c(2,1,0), 
      main=title, xlab=xlab, ylab=ylab)
  for(i in 1:ncol(dat.plot) ){
    geneset.name = colnames(dat.plot)[i]
    message(">>density for i=", i , ", geneset =", geneset.name )
    #
    avg.val = dat.plot[, i]
    lines( 0:(nrow(dat.plot)-1), avg.val, type="o", pch=19, col=cols[i], cex=0.8, lwd=1.5,)
  }
  legend(x=0, y=0.2,
         box.col = NA, bg = NA,
         title="Gene Cluster",
         legend=names(geneset.list),
         col=cols,
         ncol = 3,
         pch=19)
}
if(0){
  pdf(paste0(outputRoot, "_02_9.gDPAU.time.geneCluster_on_CellCluster.lines.pdf"), width=4.2, height = 4.0)
  Tbh.AvgLinePlot(APA.mat=gDPAU,
                  group.by="seurat_clusters", #按RNA对细胞分群，求每个位置的三个gene set的均值
                  cellinfo=cellInfo,
                  geneset.list=gene.list, #list()三个APA gene cluster
                  cols=colors.cluster, 
                  title = "DE APA gene cluster | time")
  dev.off()
}
#






#' 输入某个geneset，看每个cell cluster中 APA 的分布，可以指定x显示范围
Tbh.RidgePlot=function(APA.mat=gDPAU,
                       group.by="seurat_clusters", #按细胞分组，求每个位置的三个gene set的均值
                       group.level=0:11,
                       cellinfo=NULL,
                       features=NULL,
                       cols=NULL,
                       isCellMean=T,
                       x_lim=c(0.57, 0.78),
                       xlab="Distal polyA usage", 
                       ylab="Density",
                       title="RNA-based cell cluster"){
  #(0) params
  if(is.null(cellinfo)){
    stop("cellinfo is null!")
  }
  #
  if(is.null(features)){
    features=rownames(APA.mat)
  }
  message(">>features size:", length(features) )
  #
  if(! group.by %in% colnames(cellinfo)){
    stop(group.by, " not in cellinfo")
  }
  clazz=unique(cellinfo[, group.by])
  message(">>group.by: ", group.by, ", level: ", length(clazz))
  #
  if(is.null(cols)){
    cols=scales::hue_pal()( length(clazz) )
  }
  
  #(1) order gDPAU
  APA.mat=APA.mat[features, cellinfo$cid]

  #(2) get APA data 
  if(isCellMean){
    #get mean APA per cell
    message(">>[isCellMean==T] mean APA usage of each cell")
    avg.apa.cell = lapply( split( data.frame(t(APA.mat)), cellinfo[, group.by]), function(x){
      rowMeans(x, na.rm = T)
    } )
  }else{
    # use raw APA usage
    avg.apa.cell=list()
    for(x in clazz){
      # split( data.frame(t(APA.mat)), cellinfo[, group.by]),
      cid = cellinfo[which(cellinfo[, group.by]==x), ]$cid
      val=APA.mat[,cid] |> unlist() |> as.numeric()
      val=val[!is.na(val)]
      message(">>[isCellMean==F] every gene's APA usage, x=", x, ", len=", length(val))
      avg.apa.cell[[x]]=val
    }
    print(str(avg.apa.cell))
  }
  
  #(3) list to df
  dat.plot=do.call(rbind, lapply(names(avg.apa.cell), function(x){
    data.frame(
      cluster=x,
      val=avg.apa.cell[[x]]
    )
  }) ) |> data.frame()
  
  #(4) factor
  dat.plot$cluster=factor( dat.plot$cluster, levels = group.level )
  #(5) plot
  #library("ggridges")
  ggplot(dat.plot, aes(x = val, y=cluster, fill = as.factor(cluster))) +
    ggridges::geom_density_ridges(alpha = 0.5, show.legend = F) +
    scale_fill_manual(values = cols)+
    #scale_y_continuous( expand = c(0,0) )+
    labs(title = title,
         #fill = "RNA Cell Cluster"
         x = xlab,
         y = ylab,
         ) +
    xlim(x_lim[1], x_lim[2])+
    theme_classic(base_size = 14)
}
if(0){
  Tbh.RidgePlot(gDPAU, "seurat_clusters", cellinfo=cellInfo)
  Tbh.RidgePlot(gDPAU, "seurat_clusters", cellinfo=cellInfo, isCellMean = F, x_lim = c(-0.1, 1.1))
  #
  Tbh.RidgePlot(gDPAU, "seurat_clusters", cellinfo=cellInfo, features=gene.cluster1, isCellMean = F, x_lim = c(-0.1, 1.1))
  Tbh.RidgePlot(gDPAU, "seurat_clusters", cellinfo=cellInfo, features=gene.cluster1, isCellMean = T, x_lim = c(-0.1, 1.1))
}
#






## 3B. 熵 ----

shannon.entropy <-function(x,type='raw'){
  if(type=='raw'){
    myfreqs <- table(x)/length(x) 
    myvec <- as.data.frame(myfreqs)[,2]
  }else{
    myvec=x
  }
  -sum(myvec * log2(myvec))
}

if(0){
  # 信息熵 shannon.entropy
  # 与分组个数有关
  shannon.entropy(c(1,1,1)) #0
  shannon.entropy(c(1,1,1,1)) #0
  shannon.entropy(c(1,2,3)) #1.584963
  shannon.entropy(c(1,2,3,4)) #2 #分类数越多，值越大
  shannon.entropy(c(1,1,2,2,3,3,4,4)) #2，分类数相等，值不变
  shannon.entropy(c(1,1,2,2,3,3,4,4,4,4,4)) #1.858555，分类数相等，每组个数改变，值改变
  # 越高越混乱 / 不均一
  shannon.entropy(c(1,1,1,5)) #0.8112781
  shannon.entropy(c(1,1,1,50)) #0.8112781 #分类数不变，另一个组的值变大，值不变
  shannon.entropy(c(1,1,1,1,50)) #0.7219281
  shannon.entropy(c(1,1,1,1,50,50)) #0.9182958
  shannon.entropy(c(1,1,1,1,50,55)) #1.251629
  shannon.entropy(c(1,2,3,4,5,5)) #2.251629
  #
}



#' 每个cluster的熵指数，[0,1]之间，0表示平均，1表示特别不平均。越高越混乱
metric.entropy <-function(x, type='raw'){
  if(type=='raw'){
    myfreqs <- table(x)/length(x) 
    myvec <- as.data.frame(myfreqs)[,2]
  }else{
    myvec=x
  }
  -sum(myvec * log(myvec,length(x)))
}
if(0){
  # 指数熵 metric.entropy
  # 与分组个数无关
  metric.entropy(c(2,2,2), type="raw") #0
  metric.entropy(c(2,2,2,2,2,2), type="raw") #0
  # 0是均匀，1是最不均匀
  metric.entropy(c(1,2,3), type="raw") #1
  metric.entropy(c(1,2,3,4), type="raw") #1 分类树增多，也最多是1
  metric.entropy(c(1,1,2,2,3,3,4,4)) #0.6666667 #分类树不变，每组变多，值下降
  metric.entropy(c(1,1,1,2,2,2,3,3,2,4,4,4)) #0.5464905 #每组值变多，值继续下降
  metric.entropy(c(1,1,1,2,2,2,3,3,2,4,4,4,4,4)) #0.5053835 #其中一组内值增多，值继续下降
  # 如果只有两类，总个数一致
  metric.entropy(c(0,0,0,1,1,1), type="raw") #0.3868528 两组相等，值最大
  metric.entropy(c(0,0,0,0,1,1), type="raw") #0.3552453 一组增多，值缩小
  metric.entropy(c(0,0,0,0,0,1), type="raw") #0.251463 一组增多，值缩小
  # 调整总个数
  metric.entropy(c(0,0,0,0,0,1,1), type="raw") #0.3074497 总观测数增大，另一组增多，值增大
  metric.entropy(c(0,1), type="raw") #1 缩小到只有2组，且不同，值1
  metric.entropy(c(0,1, 1), type="raw") #0.5793802 增加一组个数，值缩小
  metric.entropy(c(0,1, 1,1), type="raw") #0.4056391 增加一组个数，值继续缩小
  #
  # 如果只有
  #
  metric.entropy(c(0,0,0,0,0,0,0,0,0,12,12,12), type="raw") #0.2263003
  metric.entropy(c(0,0,0,0,0,0,0,0,0,1,1,1), type="raw") #0.2263003
  metric.entropy(c(0,0,0,0,1,1,1), type="raw") #0.3509453
  metric.entropy(c(0,0,0,1,1,1), type="raw") #0.3868528
  metric.entropy(c(0,0,1,1,1), type="raw") #0.4181657
  metric.entropy(c(0,1,1,1), type="raw") #0.4056391
  metric.entropy(c(1,1,1), type="raw") #0
  #
  metric.entropy(c(2,2,20), type="raw") #0.5793802
  metric.entropy(c(2,2,2000), type="raw") #0.5793802
  metric.entropy(c(2,20,2000), type="raw") #1
  metric.entropy(c(2,2,20,2000), type="raw") #0.75
  metric.entropy(c(2,2,2,20,2000), type="raw") #0.5904363
  metric.entropy(c(2,2,20,20,2000), type="raw") #0.6554588

  
  # 一组数，密度分布图
  tmp=gDPAU["CD47",] |> as.numeric()
  tmp=tmp[!is.na(tmp)]
  hist(tmp,n=100)
  metric.entropy(tmp)  #0.7449594
  mean(tmp) #0.5985528
  sd(tmp) #0.1305615
  
  #
  tmp=gDPAU["GAPDH",] |> as.numeric()
  tmp=tmp[!is.na(tmp)]
  hist(tmp,n=100)
  metric.entropy(tmp)  #0.4098593
  mean(tmp) #0.9962245
  sd(tmp) #0.02070965
  
  # 求每个基因在每个cluster的指数熵
  dat=t(gDPAU) |> as.data.frame()
  dat=dat[cellInfo$cid,]
  dim(dat)
  dat[1:2, 1:3]
  digits=1
  dat.cell= sapply( split( dat, cellInfo$seurat_clusters), function(x){
    apply(x, 2, function(y){
      y=y[!is.na(y)]
      if(length(y)>1){
        # 对y矫正到0.1到1之间步长为0.1的10个值
        y2=round(y, 1)
        metric.entropy(y2)
      }else{ return( -1 ) } #异常值记作-1
    })
  }) |>t() |> data.frame()
  dat.cell$cluster=rownames(dat.cell)
  dim(dat.cell) #12 6265
  table(is.na(dat.cell))
  table(dat.cell== -1)
  #FALSE  TRUE 
  #64564 10616 
  dat.cell[1:3, 1:3]
  #       MALAT1       NCL  HNRNPA2B1
  #0 0.002410162 0.3281111 0.21445696
  #1 0.011934636 0.2389211 0.12609052
  #
  hist( dat.cell[1,] |> as.numeric(), n=100 )
  hist( dat.cell[2,] |> as.numeric(), n=100 )
  
  #
  tmp=dat.cell
  plot(x=tmp$cluster, y=tmp$GAPDH, type="o", pch=19, col="orange",
       mgp=c(2,1,0),
       ylim=c(0, 1),
       xlab="RNA-based cell cluster",
       ylab="Metric Entropy")
  #
  lines(x=tmp$cluster, y=tmp$CD47, type="o", pch=19, col="navy")
  lines(x=tmp$cluster, y=tmp$MSL1, type="o", pch=19, col="deeppink")
  lines(x=tmp$cluster, y=tmp$SCCPDH, type="o", pch=19, col="cyan")
}





#' 计算每个分组中的DPAU的一致性，默认指数熵，还可以是mean,sd
#' 
#' 1.每个基因远端使用率保留digits小数位，
#' 2.cluster内，计算指数熵/gene
#' 3.violin + boxplot
#'
#' @param APA.mat gDPAU
#' @param group.by meta.data colomn
#' @param group.level level
#' @param cellinfo meta.data
#' @param features default null means all
#' @param cols colorlist
#' @param metric 要计算的每个cluster的指标，默认是 "me" (MetricEntropy)，还可以是 "mean", "sd", 
#' "n"观测值的个数, "se"香农熵
#' @param y_lim ylim
#' @param digits pA usage 计算熵前保留的位数
#' @param xlab x label
#' @param ylab y label
#' @param title main title
#'
#' @return violin+boxplot of each group.by
#' @export
#'
#' @examples
Tbh.MetricPlot=function(APA.mat=gDPAU,
                       group.by="seurat_clusters", #按细胞分组，求每个位置的三个gene set的均值
                       group.level=NULL, #0:11, #指定group.by 的顺序
                       cellinfo=NULL,
                       features=NULL,
                       cols=NULL,
                       metric=c("mean", "sd", "me", "n", "se")[3],
                       y_lim=c(0, 1),
                       digits=1, #小数点保留几位
                       xlab="RNA-based cell cluster", 
                       ylab="Metric Entropy",
                       title="RNA-based cell cluster"){
  #(0) params
  if(is.null(cellinfo)){
    stop("cellinfo is null!")
  }
  #
  if(is.null(features)){
    features=rownames(APA.mat)
  }
  message(">>features size:", length(features) )
  #
  if(! group.by %in% colnames(cellinfo)){
    stop(group.by, " not in cellinfo")
  }
  if(is.null(group.level)){
    clazz=unique(cellinfo[, group.by])
  }else{
    clazz=group.level
  }
  message(">>group.by: ", group.by, ", level: ", length(clazz))
  #
  if(is.null(cols)){
    cols=scales::hue_pal()( length(clazz) )
  }
  if(!metric %in% c("mean", "sd", "me", "n", "se")){
    stop('metric must be one of c("mean", "sd", "me", "n", "se"), but your input: "', metirc, '"')
  }
  
  #(1) order gDPAU
  dat=t(APA.mat[features, cellinfo$cid]) |> as.data.frame()
  
  #(2) 求每个基因在每个cluster的指数熵
  dat.cell= sapply( split( dat, cellinfo[, group.by]), function(x){
    apply(x, 2, function(y){
      y=y[!is.na(y)]
      if(length(y)>1){
        if(metric=="mean"){
          val=mean(y)
        }else if(metric=="sd"){
          val=sd(y)
        }else if(metric=="me"){
          # 对y矫正: 默认保留1位小数
          y2=round(y, digits)
          val = metric.entropy(y2)
        }else if(metric=="n"){
          val=length(y)
        }else if(metric=="se"){
          # 对y矫正: 默认保留1位小数
          y2=round(y, digits)
          val=shannon.entropy(y2)
        }
      }else{
        #异常值记作-100
        val=-100
      }
      return(val)
    })
  }) |>t() |> data.frame()
  dat.cell$cluster=rownames(dat.cell) #add cluster column
  print( dim(dat.cell) ) #12 6265
  print( table(dat.cell== -1) )
  #FALSE  TRUE 
  #64564 10616 
  print(dat.cell[1:2, 1:3])
  #       MALAT1       NCL  HNRNPA2B1
  #0 0.002410162 0.3281111 0.21445696
  #1 0.011934636 0.2389211 0.12609052
  
  #(3) wide to long
  #library(tidyr)
  dat.long = tidyr::gather(data = dat.cell, key = gene, value = value, -c(cluster)) #保留cluster列
  print(head(dat.long, n=2))
  #  cluster   gene value
  #1       0 MALAT1     1
  #2       1 MALAT1     1
  
  #(4) plot
  # cluster as factor
  dat.long$cluster = factor(dat.long$cluster, levels = clazz )
  # filter: rm -100 value
  dat.long = dat.long[which(dat.long$value!=-100), ]
  print(summary(dat.long$value))
  if(metric %in% c("me", "se")){ title=sprintf("%s (digits=%d)", title, digits) }
  if(is.null(y_lim)){
    y_lim=c(min(dat.long$value), max(dat.long$value))
  }
  #violin-boxplot
  ggplot(dat.long, aes(x=cluster, y=value))+
    geom_violin( aes(fill=cluster), alpha=0.5, show.legend = F, scale = "width")+
    geom_boxplot(outliers = F, width=0.2)+
    scale_fill_manual(values=cols)+
    labs(x=xlab, y=ylab, title=title)+
    ylim(y_lim[1], y_lim[2])+
    theme_classic(base_size = 14)+theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
    )
}
if(0){
  Tbh.MetricPlot(gDPAU, group.by="seurat_clusters", group.level = 0:11, cellinfo = cellInfo)
  Tbh.MetricPlot(gDPAU, group.by="seurat_clusters", group.level = 0:11, cellinfo = cellInfo, digits=2)
  #
  Tbh.MetricPlot(gDPAU, group.by="time", cellinfo = cellInfo, xlab="Time")
  Tbh.MetricPlot(gDPAU, group.by="time", cellinfo = cellInfo, xlab="Time", digits=2)
  
  #mean
  Tbh.MetricPlot(gDPAU, group.by="time", cellinfo = cellInfo, 
                 metric="mean",
                 features = gene.cluster3,
                 xlab="Time", 
                 y_lim = c(0, 0.75),
                 ylab="Average APA usage")
  #sd
  Tbh.MetricPlot(gDPAU, group.by="time", cellinfo = cellInfo, 
                metric="sd",
                #features = gene.cluster3,
                xlab="Time", 
                y_lim = c(0, 0.75),
                ylab="Average APA usage")
}
#










## 4. FeaturePlot ----

#' FeaturePlot for pA usage
#'
#' @param obj Seurat object with cid as cell id in meta.data
#' @param APA_df pA usage data.frame, DPAU or gDPAU matrix
#' @param symbol gene symbol
#' @param reduction umap or pca
#' @param legendTitle fig legend title
#' @param pt.size point size
#' @param dims the dimension for x and y axis, default c(1,2)
#' @param cols three color names for (low, high, NA) pA usage value
#'
#' @return
#' @export
#'
#' @examples
Tbh.FeaturePlot = function(obj, 
                           APA_df, 
                           symbol,
                           reduction = "umap",
                           legendTitle="DPAU",
                           pt.size = 0.1,
                           dims=c(1,2),
                           cols = c("blue", "red", "#efefef")){
  #(0) para settings
  if(!(symbol %in% rownames(APA_df))){
    stop("Symbol not in APA df")
  }
  if(!(symbol %in% rownames(obj))){
    stop("Symbol not in Seurat obj")
  }
  
  #(1) order by cell id in Seurat object
  APA_df=APA_df[, obj@meta.data$cid]
  
  #(2) add pA usage to Seurat Object
  obj@meta.data$apa01 = APA_df[symbol, ] |> unlist()
  #
  message("1> is NA: for gene ", symbol, ":")
  tb=table(is.na(obj@meta.data$apa01) )
  print(tb)
  
  #(3) plot
  Seurat::FeaturePlot(obj, features = "apa01",  reduction = reduction, dims=dims,
              pt.size = pt.size)+
    ggtitle( sprintf("%s(n=%s)", symbol, tb[1]) )+
    scale_color_gradient(name=legendTitle, low = cols[1], high = cols[2], na.value = cols[3])
}
#
if(0){
  pdf(paste0(outputRoot, keyword, "_03_1.APA.UMAP.PCA.pdf"), width=5.97, height = 3)
  Tbh.FeaturePlot(scObj, gDPAU, "NOTCH1") +
    Tbh.FeaturePlot(scObj, gDPAU, "NOTCH1", reduction = "pca") + patchwork::plot_layout(ncol = 2, guides = 'collect')
  dev.off()
}








#' 计算一系列基因的APA mean score/cell，并可视化(pca/umap)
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
Tbh.FeatureScorePlot = function(obj,
                                APA_df=gDPAU,
                                features=NULL, #gene list
                                reduction = "umap",
                                legendTitle="gDPAU",
                                pt.size = 0.1,
                                dims=c(1,2),
                                title.prefix="",
                                #cols = c("#E64B35", "#4DBBD5", "#3C5488") 
                                cols = c("blue", "red", "#efefef")
                                ){
  #(0) para settings
  if( is.null(features) ){
    features = rownames(APA_df)
  }else if(!all(features %in% rownames(APA_df))){
    stop("features not all in APA df")
  }

  #(1) order by cell id in Seurat object
  APA_df = APA_df[, obj@meta.data$cid]

  #(2) calc score: mean APA of geneset
  apa.per.cell = colMeans(APA_df[features, ], na.rm = T)

  #(3) add pA usage to Seurat Object
  obj@meta.data$apa01 = as.numeric( apa.per.cell )
  message("1> NA number for geneset ", title.prefix, ":")
  tb=table(is.na(obj@meta.data$apa01) )
  print(tb)

  #(4) plot
  Seurat::FeaturePlot(obj, features = "apa01",  reduction = reduction, dims=dims,
                      pt.size = pt.size)+
    ggtitle( sprintf("%s\ncell=%s", title.prefix, tb[1]) )+
    scale_color_gradient(name=legendTitle, low = cols[1], high = cols[2], na.value = cols[3])
}
if(0){
  plot001 = function(features=gene.cluster1,
                     title.prefix="APA Gene cluster1",
                     reduction = "pca",
                     color.high=colors.cluster[1],
                     ...){
    Tbh.FeatureScorePlot(scObj, APA_df=gDPAU, features=features,
                         title.prefix=title.prefix,
                         reduction = reduction,
                         cols = c("#efefef", color.high, "black"),...)
    
  }
  plot001(gene.cluster1, "APA Gene cluster1", "umap", colors.cluster[1]) +
    plot001(gene.cluster1, "APA Gene cluster1", "pca", colors.cluster[1])
}
#








## 5. CorrelationPlot ====

## annotate p value in figure
## v2.0: if p>=0.01, then show p directly with 3 digits.
# if p<0.01, then using scientific mark, with 2 digits.
transPvalue2=function(p0){
  #p0=1.2e-52; p0
  if(p0<0.01){
    p0=formatC(p0, format="e", digits=2);#p0 #"1.2e-52"
    # split by e
    p0=strsplit(p0, "e")[[1]]; #p0 #[1] "1.2" "-52"
    # plot
    label = paste0( 'italic(P)~"="~',p0[1],'~"\u00d7"~10^',p0[2])
  }else{
    p0=round(p0,3); #p0 #保留2位
    label = paste0( 'italic(P)~"=" ~', p0 )
  }
  return(label)
}




#' Correlation plot of geneA' apa and geneB's Expression
#'
#' @param dat.apa pA usage matrix
#' @param dat.RNA RNA expression matrix in log(normalized + 1) Or Seurat data slot
#' @param gene.apa gene symbol
#' @param gene.RNA gene symbol
#' @param cid cell id list
#' @param loc.x location for annotation in fig
#' @param loc.y location for annotation in fig
#' @param xmin x limit min
#' @param xmax x limit max
#' @param method correlation method
#' @param mim.cell.num minimum cell number for correlation test
#' @param anno.size font size for annotation
#'
#' @return ggplot object
#' @export
#'
#' @examples
Tbh.CorrPlot=function(dat.apa, dat.RNA, gene.apa=NULL, gene.RNA=NULL, 
                      cid=NULL, 
                      loc.x=16, loc.y=10, 
                      xmin=0, xmax=1,
                      method = 'spearman',
                      mim.cell.num=3, anno.size=4){
  #(0) para settings
  # two symbol must give one
  if(is.null(gene.apa) && is.null(gene.RNA)){
    stop("Must input one gene symbol")
  }else if(is.null(gene.apa)){
    gene.apa=gene.RNA
  }else if(is.null(gene.RNA)){
    gene.RNA=gene.apa
  }
  
  # gene must in each dataset
  stopifnot( gene.apa %in% rownames(dat.apa) )
  stopifnot( gene.RNA %in% rownames(dat.RNA) )
  
  # common cid
  if(is.null(cid)){
    cid = intersect(colnames(dat.apa), colnames(dat.RNA))
  }else{
    cid=as.character(cid);
    gene.diff=setdiff(cid, colnames(dat.apa))
    if( length(gene.diff)>0 ){
      warning("cell not in apa dataset: ", gene.diff |> jsonlite::toJSON() , immediate. = T)
    }
    
    gene.diff=setdiff(cid, colnames(dat.RNA))
    if( length(gene.diff)>0 ){
      warning("cell not in RNA dataset: ", gene.diff |> jsonlite::toJSON() , immediate. = T)
    }
    cid=intersect(cid, colnames(dat.apa))
    cid=intersect(cid, colnames(dat.RNA))
  }
  message("0> total cell number:", length(cid))
  
  #(1) get data
  apa=dat.apa[gene.apa, cid] |> as.numeric()
  rna=dat.RNA[gene.RNA, cid] |> as.numeric()
  #(2) filter out NA
  rna2=rna[which(!is.na(rna) & !(is.na(apa)))]
  apa2=apa[which(!is.na(rna) & !(is.na(apa)))]
  #(3) get correlation and p
  if(length(rna2) < mim.cell.num){
    stop(paste0('3>Error: can NOT do correlation test, must >=', mim.cell.num, ' observations: ', length(apa2))) # at leat 3
  };
  # do test
  rs=cor.test(rna2, apa2, method = method) #default spearman correlation
  r=rs$estimate; #[1] -0.8427099
  r0=round(r,2); #r0
  p0=rs$p.value;
  label=paste0("atop(rho~\"=\"~", r0, "," ,transPvalue2(p0),")");
  
  #(4)plot
  library(ggplot2)
  g1=ggplot(data.frame(apa=apa2, rna=rna2), aes(apa, rna))+
    geom_point(size=0.3, color='black')+ xlim(xmin, xmax)+
    theme_bw(base_size = 12)+ stat_smooth(method='lm')+
    annotate(geom="text", loc.x, loc.y, label= label, parse=T, size=anno.size)
  # if same, simple 
  if(gene.apa== gene.RNA){
    g2=g1+labs(x = 'Distal pA usage', y = 'Gene Expression(log2)')+
      ggtitle(sprintf("apa&RNA:%s |%s",gene.apa, method))
  #if not same, set at xlabel, ylabel
  }else{
    g2=g1+labs(x = sprintf('Distal pA usage [%s]', gene.apa), 
          y = sprintf('Gene Expression(log2) [%s]', gene.RNA ) )+
      ggtitle(sprintf("apa:%s, RNA:%s \n%s",gene.apa, gene.RNA, method))
  }
  return(g2)
}
#


dat=scObj@assays$RNA@data |> as.data.frame()
colnames(dat)=scObj@meta.data$cid
dat[1:3, 1:3]

Tbh.CorrPlot(gDPAU, dat, gene.apa="CD47", gene.RNA="CD47", loc.x=0.15, loc.y=2.5)

if(0){
  pdf( paste0( outputRoot, keyword, "_05_1.cor_apa_RNA.CorrPlot.pdf"), width=3, height=3)
  Tbh.CorrPlot(gDPAU, dat, gene.apa="NUTF2", gene.RNA="NUTF2", loc.x=0.15, loc.y=2.5)
  ## Tbh.CorrPlot(gDPAU, dat, gene.apa="CDKN2B", loc.x=0.15, loc.y=2.5)

  # neg
  Tbh.CorrPlot(gDPAU, dat, gene.apa="BLOC1S5", loc.x=0.25, loc.y=2)
  Tbh.CorrPlot(gDPAU, dat, gene.apa="KRAS", loc.x=0.7, loc.y=2)
  ## Tbh.CorrPlot(gDPAU, dat, gene.apa="BST2", loc.x=0.2, loc.y=2)
  
  Tbh.CorrPlot(gDPAU, dat, gene.apa="CDK6", loc.x=0.25, loc.y=3)
  ## Tbh.CorrPlot(gDPAU, dat, gene.apa="CCNB2", loc.x=0.25, loc.y=3)
  Tbh.CorrPlot(gDPAU, dat, gene.apa="MRPL43", loc.x=0.25, loc.y=2.5)
  Tbh.CorrPlot(gDPAU, dat, gene.apa="ISCU", loc.x=0.25, loc.y=2.5)
  #
  Tbh.CorrPlot(gDPAU, dat, gene.apa="CSTF2", loc.x=0.25, loc.y=2.5)
  Tbh.CorrPlot(gDPAU, dat, gene.apa="CSTF2", gene.RNA="NUDT21", loc.x=0.75, loc.y=1.5)
  #"ADA2","CDC14A","SNHG4"
  Tbh.CorrPlot(gDPAU, dat, gene.apa="ADA2", gene.RNA="ADA2", loc.x=0.75, loc.y=1.5)
  Tbh.CorrPlot(gDPAU, dat, gene.apa="CDC14A", gene.RNA="CDC14A", loc.x=0.75, loc.y=1.5)
  ## Tbh.CorrPlot(gDPAU, dat, gene.apa="SNHG4", gene.RNA="SNHG4", loc.x=0.75, loc.y=1.5)
  dev.off()
}





Tbh.CorrPlotWithMargin=function(...){
  g1=Tbh.CorrPlot(...);
  dat=g1$data
  library(ggpubr)
  ggscatterhist(
    dat, x = 'apa', y = "rna",
    size = 0.5, alpha = 0.6,
    #palette = c("#00AFBB", "#E7B800", "#FC4E07"),
    margin.params = list(fill="#00AFBB", color = "black", size = 0.2),
    ggtheme = theme_classic() +
      theme(panel.background = element_rect(fill="#00112200", color="black"))
  )
}
#
if(0){
  Tbh.CorrPlot(gDPAU, dat, gene.apa="CDC14A", gene.RNA="CDC14A", loc.x=0.75, loc.y=1.5)
  Tbh.CorrPlotWithMargin(gDPAU, dat, gene.apa="CDC14A", gene.RNA="CDC14A", loc.x=0.75, loc.y=1.5)
}

#








## 6.DotPlot ----
de.18hvs0h |> head()
#                nA  nB     meanA       meanB        sdA        sdB        p_val           gene    p_val_adj         fc       delta
#RNF220         667 734 0.3620690 0.050365428 0.35993727 0.16010441 3.472234e-81         RNF220 7.645859e-78  7.1888401  0.31170358
#WDR74          603 129 0.9978820 0.502117192 0.03006467 0.48975148 1.089146e-74          WDR74 1.199149e-71  1.9873487  0.49576476
#KCNQ5          414 183 0.6645741 0.036826197 0.34916025 0.13952810 7.467611e-67          KCNQ5 5.481227e-64 18.0462320  0.62774790

# symbol, group, n, avg
# CD47     0h   10  0.20
# CD47    18h   200  0.60
# CD47    48h   30  0.30



library(ggplot2)
ggplot(de.18hvs0h[1:10, ], aes(x=gene, y=gene, color=delta, size=nA)) + 
  geom_point(shape=19)+
  #scale_color_gradient(low = "lightgrey", high = "red")+
  scale_color_gradient2(low = "navy", mid = "yellow", high = "red", midpoint = 0.5)+
  theme_classic()+
  RotatedAxis()


#' Dot plot for APA data
#' 
#' v0.2 add set order: group
#'
#' @param DpA.df DPAU matrix
#' @param features gene list
#' @param cellinfo df
#' @param group.by col name in cellinfo
#' @param cols colors for dots: c(low, high)
#' @param col.min not used
#' @param col.max not used
#' @param dot.min not used
#' @param dot.scale not used
#' @param scale use raw DPAU or scale among one gene(default=T)
#' @param scale.by not used
#' @param scale.min not used
#' @param scale.max not used
#'
#' @return
#' @export
#'
#' @examples
Tbh.DotPlot=function(DpA.df, features,
                     cellinfo, group.by, 
                     
                     cols = c("lightgrey", "red"),
                     col.min = -2.5, col.max = 2.5, dot.min = 0, dot.scale = 6, 
                     scale=T,
                     scale.by = "radius", scale.min = NA, scale.max = NA){
  #(0) para settings
  stopifnot(group.by %in% colnames(cellinfo))
  
  #(1) get symbol, if not in matrix, print out
  gene.symbol=intersect(features, rownames(DpA.df))
  stopifnot( length(gene.symbol) > 0)
  if(length(gene.symbol) < length(features)){
    warning("0> some features NOT exists in pA usage matrix:", setdiff(features, gene.symbol) |> jsonlite::toJSON(), 
            immediate. = T, call. = T);
  }
  # subset
  DpA.df=DpA.df[gene.symbol, ]
  
  #(2) get cid by group
  cid=cellinfo$cid;
  stopifnot(length(cid) == length(colnames(DpA.df)))
  cid.list = split(cellinfo$cid, cellinfo[, group.by])
  #print(names(cid.list)) #"0h"  "18h" "48h"

  #(3) get data
  # symbol, group, n, avg, sd, pct
  # CD47     0h   10  0.20
  # CD47    18h   200  0.60
  # CD47    48h   30  0.30
  data.plot = lapply(cid.list, function(cids){
    dat.use=DpA.df[, cids, drop=F]
    lapply(rownames(dat.use), function(symbol){
      x=dat.use[symbol, ] |> as.numeric()
      x2=x[!is.na(x)]
      return(data.frame(
        symbol=symbol,
        n=length(x2),
        N=length(x),
        pct=length(x2)/length(x),
        avg = mean(x2),
        sd = sd(x2)
      ))
    })
  })
  # combine by group level
  data.plot2=lapply(names(cid.list), function(level.uniq){
    dat=do.call(rbind, args=data.plot[[level.uniq]]);
    dat$group=level.uniq;
    return(dat)
  })
  
  # combine list
  data.plot3=do.call(rbind, args=data.plot2)
  
  #(4) avg scale by symbol
  if(scale){
    data.plot4 = sapply(X=unique(x=data.plot3$symbol), 
                        FUN = function(x){
                          data.use = data.plot3[data.plot3$symbol==x, "avg"]
                          data.use = scale(x=data.use)
                          
                          # modify data outside this scope: <<-
                          data.plot3[data.plot3$symbol==x, ]$avg <<- data.use[,1]
                          
                          return(data.use)
                        })
  }
  
  # set order: symbol
  data.plot3$symbol = factor(data.plot3$symbol, levels=gene.symbol)
  
  # set order: group
  if("factor"==class(cellinfo[, group.by])){
    data.plot3$group=factor(data.plot3$group, levels = levels(cellinfo[, group.by]))
  }
  
  #(5) plot
  # group.by="seurat_clusters"
  # color-> mean DPAU in each group; avg.DPAU
  # size-> cell number; pct.DPAU, pct
  library(ggplot2)
  plot=ggplot(data.plot3, aes(x=symbol, y=group, color=avg, size=pct)) + 
    geom_point(shape=19)+
    theme_classic(base_size = 12)+
    theme(axis.text.x = element_text(angle = 45, hjust = 1) )+
    labs(x="Features", y="Identity", title="Distal pA usage")
  if(length(cols) == 3){
    plot = plot + scale_color_gradient2(low = cols[1], mid = cols[2], high = cols[3], midpoint = 0)
  }else{
    plot = plot+scale_color_gradient(low = cols[1], high = cols[2])
      #scale_color_gradient(low = "lightgrey", high = "red")+
  }
  plot <- plot + guides(
    color = guide_colorbar(title = "Average"),
    size = guide_legend(title = "Percent")
  )
  return(plot)
};

if(0){
  Tbh.DotPlot(gDPAU, features = c("CD47", "CD7", "STAT5B", "CD5", "PSMD12", "PSMD7"),
            cellinfo = cellInfo, group.by = "time")
  Tbh.DotPlot(gDPAU, features = c("CD47", "CD7", "STAT5B", "CD5", "PSMD12", "PSMD7"),
              cellinfo = cellInfo, group.by = "time", scale = F)
  
  Tbh.DotPlot(gDPAU, features = c("CD47", "CD7", "STAT5B", "CD5", "PSMD12", "PSMD7"),
              cellinfo = cellInfo, group.by = "time", scale = F)
  
  Tbh.DotPlot(gDPAU, features = c("CD47", "CD7", "CD54"),
              cellinfo = cellInfo, group.by = "seurat_clusters")

  # More genes
  de.18hvs0h %>% filter(p_val_adj<0.05) |> dim()
  #[1] 900  11
  de.18hvs0h %>% filter(p_val_adj<0.05 & abs(delta) >0.3 ) |> dim()
  #[1] 343  11
  
  tmp1= de.18hvs0h %>% filter(p_val_adj<0.05 & abs(delta) >0.3 ) %>% 
    arrange(delta) |> head(30)
  tmp2= de.18hvs0h %>% filter(p_val_adj<0.05 & abs(delta) >0.3 ) %>% 
    arrange(delta) |> tail(30)
  tmp= rbind(tmp1, tmp2) |> pull(gene); length(tmp)
  Tbh.DotPlot(gDPAU, features = c("CD47", "CD7", "STAT5B", "CD5", "PSMD12", "PSMD7", tmp),
              cellinfo = cellInfo, group.by = "time", scale = T, cols = c("navy", "yellow", "red"))
  Tbh.DotPlot(gDPAU, features = c("CD47", "CD7", "STAT5B", "CD5", "PSMD12", "PSMD7", tmp),
              cellinfo = cellInfo, group.by = "time", scale = F, cols = c("navy", "red"))
  
  
  # deAPA.back.slow, 2pA genes DE between time
  Tbh.DotPlot(gDPAU, features = deAPA.back.slow,
              cellinfo = cellInfo, group.by = "time")
  # separate to 2 types
  Tbh.DotPlot(gDPAU, features = intersect(deAPA.back.slow, genes.sameExon.yes),
              cellinfo = cellInfo, group.by = "time") + ggtitle("sameExon:yes")
  Tbh.DotPlot(gDPAU, features = intersect(deAPA.back.slow, genes.sameExon.no),
              cellinfo = cellInfo, group.by = "time") + ggtitle("sameExon:no")
}


