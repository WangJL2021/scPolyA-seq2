# Aim: swap 18h, 48h
gDPAU=read.table("/data/wangjl/scPolyA-seq2/chenxi/PBMC/DPAU/Matrix_01_generalDPAU-old.txt")

dim(gDPAU) #6264 3066
gDPAU[1:3, 1:3]




# swap 18h vs 48h
cids=colnames(gDPAU)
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






# write
colnames(gDPAU)=cids
write.table(gDPAU, "/data/wangjl/scPolyA-seq2/chenxi/PBMC/DPAU/Matrix_01_generalDPAU.txt", quote=F)


