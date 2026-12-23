# load dataset

# 1 load exp data ----
# (1) load rna matrix
library(Seurat)
scObj=readRDS("/data/wangjl/scPolyA-seq2/chenxi/PBMC/UMAP/star_solo/scObj_final-PBMC_8plates.Star_Solo_PC25res0.8.CellCycle.withDEG.Seurat.Rds")
scObj #2968, 0-9 clusters

DimPlot(scObj, label=T)
DimPlot(scObj, group.by="time", label=T)

rnaM=scObj@assays$RNA@counts


# (2) Cell info
cellInfo=scObj@meta.data
rownames(cellInfo)=cellInfo$cid
cellInfo[1:3, ]


# (3)get UMAP
coord = FetchData(scObj, vars=c("cid","UMAP_1", "UMAP_2", "PC_1", "PC_2"))
rownames(coord)=coord$cid
coord=coord[cellInfo$cid, ]
head(coord)

cellInfo=cbind(cellInfo, coord[, -1])


# (4) get cid of time
library(dplyr)
cid.0h= scObj@meta.data |> filter(time=="0h") |> pull("cid"); str(cid.0h) #718
cid.18h= scObj@meta.data |> filter(time=="18h") |> pull("cid"); str(cid.18h) #1117
cid.48h= scObj@meta.data |> filter(time=="48h") |> pull("cid"); str(cid.48h) #1133





# 2. load APA data ----
# (1) load pA site
apaSite=read.table("/data/wangjl/scPolyA-seq2/chenxi/PBMC/annotate/pasPostions_siteAndIncludes_PY_chr_location_rmMT_noInnerPrime_CellCounts_symbol_pASignalsDistance.bed",
            header = T, sep=" ", stringsAsFactors = F)
row.names(apaSite)=apaSite$pasName
dim(apaSite) #40820    36
apaSite[1:3, ]
# table(apaSite$motif)

# (2)get pA number per genes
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
head(dat.pA_num, 2)
#   gene pANum
#2  A1BG     1
#3 A2ML1     1




# (3) load pA matrix
apaM=read.table("/data/wangjl/scPolyA-seq2/chenxi/PBMC/annotate/apa_matrix_merge_CellCounts.txt", header = T, row.names = 1, stringsAsFactors = F, sep="\t")
colnames(apaM)=sub("\\.", "_", colnames(apaM)) #replace . to _
apaM=apaM[, cellInfo$cid] #order
dim(apaM) #40820  2968
head(apaM[, 1:5])


# (4) load DPAU
DPAU=read.table("/data/wangjl/scPolyA-seq2/chenxi/PBMC/DPAU/0_DPAU_2440x3066.df.txt")
DPAU=DPAU[, cellInfo$cid]
dim(DPAU) #2440 2968
DPAU[1:3, 1:3]
#      AAACACCA_0hRep1 AAACGAGA_0hRep1 AACAGTGT_0hRep1
#AAMP               NA              NA              NA
#AARS1              NA              NA              NA
#AASDH              NA              NA              NA


# (5) tandem / exon switch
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


# (6) load gDPAU
gDPAU=read.table("/data/wangjl/scPolyA-seq2/chenxi/PBMC/DPAU/Matrix_01_generalDPAU.txt")
gDPAU=gDPAU[, cellInfo$cid]
dim(gDPAU) #6264 2968
gDPAU[1:3, 1:3]
#          AAACACCA_0hRep1 AAACGAGA_0hRep1 AACAGTGT_0hRep1
#MALAT1          0.2862189       0.2937420       0.2905430
#NCL             0.6539834       0.4021135       0.8074012
#HNRNPA2B1       0.8345455       0.8441558       0.8672521




# colorsets
colorset.time=c("0h"="#FFA500", "18h"="#4876FF", "48h"="#FF1493");

colorset.cluster = c("#E64B35","#4DBBD5","#DC0000", "#3C5488","#F39B7F","#8491B4",
                     "#91D1C2","#00A087","#7E6148","#B09C85", "#F2AF1C", "#668C13" ); colorset.cluster

