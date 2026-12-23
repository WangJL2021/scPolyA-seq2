# Aim: change RNA Rds time points.

library(Seurat)
scObj=readRDS("/data/wangjl/scPolyA-seq2/chenxi/PBMC/UMAP/star_solo/scObj_final-PBMC_8plates.Star_Solo_PC25res0.8.CellCycle.withDEG.Seurat-old.Rds")
DimPlot(scObj, label=T)

options(width=200)

head(scObj@meta.data, 3)
#           orig.ident nCount_RNA nFeature_RNA time percent.MT percent.RP RNA_snn_res.0.6 seurat_clusters RNA_snn_res.0.8    S.Score   G2M.Score Phase old.ident             cid seurat_cid
#AAACACCA_1     0hRep1      45113         2173   0h   4.528628   35.01208               6               7               7 -0.1619478 -0.07448709    G1         7 AAACACCA_0hRep1 AAACACCA_1
#AAACGAGA_1     0hRep1      56217         2290   0h   5.347137   33.76025               6               7               7 -0.1586899 -0.08012947    G1         7 AAACGAGA_0hRep1 AAACGAGA_1
#AAACTTAG_1     0hRep1      53259         2304   0h   3.835971   32.87895               6              11              11 -0.1858813 -0.13132142    G1        11 AAACTTAG_0hRep1 AAACTTAG_1

# 需要修改的列
table(scObj@meta.data$orig.ident)
# 0hRep1  0hRep2 18hRep1 18hRep2 18hRep3 48hRep1 48hRep2 48hRep3 
#    384     383     384     381     383     384     384     383

table(scObj@meta.data$time)
#  0h  18h  48h 
# 767 1148 1151

tail(scObj@meta.data$cid, 2)
#[1] "TTTGTGCA_48hRep3" "TTTGTTGC_48hRep3"

scObj@assays$RNA@data[1:3, 1:3]
#3 x 3 sparse Matrix of class "dgCMatrix"
#       AAACACCA_1 AAACGAGA_1 AAACTTAG_1
#SAMD11          .          .          .
#NOC2L           .          .          .
#KLHL17          .          .          .





# 修改
md <- scObj@meta.data

# 1) 互换 orig.ident 中的 18h <-> 48h
md$orig.ident <- as.character(md$orig.ident)
md$orig.ident <- sub("^18h", "TMP", md$orig.ident)
md$orig.ident <- sub("^48h", "18h", md$orig.ident)
md$orig.ident <- sub("^TMP", "48h", md$orig.ident)
table(md$orig.ident)
# 0hRep1  0hRep2 18hRep1 18hRep2 18hRep3 48hRep1 48hRep2 48hRep3 
#    384     383     384     384     383     384     381     383

# 2) 重新派生 time（orig.ident 里 "0hRep1" -> "0h"）
md$time <- sub("Rep[0-9]+$", "", md$orig.ident)
table(md$time)
#  0h  18h  48h 
# 767 1151 1148

# 3) 重新派生 cid：rowname 去掉末尾的 "_<数字>"，拼接新的 orig.ident
#    原规则：cid = 去掉 rowname 末尾 _ 后数字 + "_" + orig.ident
barcode_base <- sub("_[0-9]+$", "", rownames(md))
md$cid <- paste0(barcode_base, "_", md$orig.ident)


# 4) add factors
str(md)
str(md$time)
tail(md$cid)

unique(md$time)
unique(md$orig.ident)

md$time=factor(md$time, levels=c("0h", "18h", "48h"))
md$orig.ident=factor(md$orig.ident, levels=c("0hRep1", "0hRep2", "18hRep1", "18hRep2", "18hRep3", "48hRep1", "48hRep2", "48hRep3"))

unique(md$time)
unique(md$orig.ident)


# 5) 写回
scObj@meta.data <- md


# 6) rm cluster c(10,11)
scObj=subset(scObj, seurat_clusters %in% c(0:9) )
scObj@meta.data$seurat_clusters=scObj@meta.data$seurat_clusters |> droplevels()


# 7) add Idents
Idents(scObj)="seurat_clusters"

Idents(scObj) |> str() #Factor w/ 10 levels "0","1","2","3",..: 8 8 10 9 7 7 7 7 7 7 ...
head(scObj$seurat_clusters)
# AAACACCA_1 AAACGAGA_1 AACAGTGT_1 AACGATAA_1 AACGGGTT_1 AAGAAGGA_1 
#          7          7          9          8          6          6 
# Levels: 0 1 2 3 4 5 6 7 8 9


# 8) 验证
table(scObj$orig.ident)
table(scObj$time)
tail(scObj$cid, 2)
head(scObj@meta.data, 3)
subset(scObj@meta.data, orig.ident == "18hRep1")[1:2, c("orig.ident","time","cid")]


# 组间比较: 删除
str(scObj)
names(scObj@misc) #[1] "markers"
# 如果确认名称为 "markers"，直接赋值为 NULL 即可删除
# scObj[["markers"]] <- NULL
scObj@misc$markers <- NULL
names(scObj@misc) #character(0)



# save
saveRDS(scObj, "/data/wangjl/scPolyA-seq2/chenxi/PBMC/UMAP/star_solo/scObj_final-PBMC_8plates.Star_Solo_PC25res0.8.CellCycle.withDEG.Seurat.Rds") #409M





# drawings

outputRoot="/data/wangjl/scPolyA-seq2/chenxi/PBMC/UMAP/"
keyword="sample"

# (1)
wjl@meta.data$orig.ident=factor(wjl@meta.data$orig.ident, levels = c("0hRep1",  "0hRep2",
    "18hRep1", "18hRep2", "18hRep3",
    "48hRep1", "48hRep2", "48hRep3")
)
Idents(wjl)="orig.ident"
g1=DimPlot(wjl, label = F,
  split.by = "orig.ident",
  #group.by = "orig.ident",
  reduction = 'pca',
  ncol=4,
  cols=colorset.sample)
#
pdf( paste0(outputRoot, keyword, "_01_8samples_umap.pdf"), width=7, height=3.8)
g1
dev.off()

# (2)
g2=DimPlot(wjl, group.by="orig.ident", reduction = 'pca', cols=colorset.sample ); g2

pdf( paste0(outputRoot, keyword, "_02_8samples_umap_small.pdf"), width=4, height=3.1)
g2
dev.off()


# (3)
DimPlot(scObj, reduction = "umap", label = F, 
        cols = colorset.sample,
        pt.size=0.5,group.by = "orig.ident")



VlnPlot(scObj, features = c("nFeature_RNA", "nCount_RNA", "percent.MT"), ncol = 3, group.by = "orig.ident")


