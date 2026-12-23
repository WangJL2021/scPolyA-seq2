# Aim: swap 18h, 48h
DPAU=read.table("/data/wangjl/scPolyA-seq2/chenxi/PBMC/DPAU/0_DPAU_2440x3066-old.df.txt")

dim(DPAU) #2440 3066
DPAU[1:3, 1:3]




# swap 18h vs 48h
cids=colnames(DPAU)
str(cids) #chr [1:3066] "AAACACCA_0hRep1" "AAACGAGA_0hRep1" "AAACTTAG_0hRep1" ...
tail(cids, 4) #"TTTCTCAT_48hRep3" "TTTGAGTC_48hRep3" "TTTGTGCA_48hRep3" "TTTGTTGC_48hRep3"


sub(".*_(.*?)Rep.*", "\\1", cids) |> table()
# 0h  18h  48h 
# 767 1148 1151


# 替换
cids <- sub("18h", "TMP", cids)
cids <- sub("48h", "18h", cids)
cids <- sub("TMP", "48h", cids)

sub(".*_(.*?)Rep.*", "\\1", cids) |> table()
# 0h  18h  48h 
# 767 1151 1148 


tail(cids, 4)
# "TTTCTCAT_48hRep3" "TTTGAGTC_48hRep3" "TTTGTGCA_48hRep3" "TTTGTTGC_48hRep3" # old
# "TTTCTCAT_18hRep3" "TTTGAGTC_18hRep3" "TTTGTGCA_18hRep3" "TTTGTTGC_18hRep3" # now


# write
colnames(DPAU)=cids
write.table(DPAU, "/data/wangjl/scPolyA-seq2/chenxi/PBMC/DPAU/0_DPAU_2440x3066.df.txt", quote=F)


