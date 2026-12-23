# Aim: change APA matrix

apaMat=read.table("/data/wangjl/scPolyA-seq2/chenxi/PBMC/annotate/apa_matrix_merge_CellCounts-old.txt", header=T, row.names=1, check=F)

dim(apaMat) #[1] 40820  3072
apaMat[1:3,1:4]
#              AGTAAACC-0hRep1 CCGTTTAG-0hRep1 GACGCCGA-0hRep1 TTACGGTT-0hRep1
#chr1:16442:-                0               0               0               0
#chr1:633932:-               0               0               0               0
#chr1:944215:-               0               0               0               0

sub(".*-(.*?)Rep.*", "\\1", colnames(apaMat)) |> table()
#  0h  18h  48h 
# 768 1152 1152 


# swap 18h vs 48h
cids=colnames(apaMat)
str(cids) #chr [1:3072] "AGTAAACC-0hRep1" "CCGTTTAG-0hRep1" "GACGCCGA-0hRep1" ...
tail(cids, 4) #[1] "ATGCTGTC-48hRep3" "TGTACAAA-48hRep3" "CACGGCCT-48hRep3" "GCATATGG-48hRep3"


# 替换
cids <- sub("18h", "TMP", cids)
cids <- sub("48h", "18h", cids)
cids <- sub("TMP", "48h", cids)

tail(cids, 4) #[1] "ATGCTGTC-18hRep3" "TGTACAAA-18hRep3" "CACGGCCT-18hRep3" "GCATATGG-18hRep3"

# check
sub(".*-(.*?)Rep.*", "\\1", cids) |> table()
#  0h  18h  48h 
# 768 1152 1152

# save
colnames(apaMat)=cids
write.table(apaMat, "/data/wangjl/scPolyA-seq2/chenxi/PBMC/annotate/apa_matrix_merge_CellCounts.txt", quote=F, sep="\t")



# check load as TBH
apaM2=read.table("/data/wangjl/scPolyA-seq2/chenxi/PBMC/annotate/apa_matrix_merge_CellCounts.txt", header = T, row.names = 1, stringsAsFactors = F, sep="\t")
dim(apaM2) #40820  3072
colnames(apaM2)=sub("\\.", "_", colnames(apaM2)) #replace . to _
#apaM2=apaM2[, cellInfo$cid] #order
dim(apaM2) #40820  3066
head(apaM2[, 1:5])
