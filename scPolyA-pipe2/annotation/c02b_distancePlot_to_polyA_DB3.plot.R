# plot distance to polyA_DB3

#outputRoot="/docker/jinwf/wangjl/scPolyA-seq2/chenxi/PBMC/annotate/bed/"
outputRoot="/data/wangjl/scPolyA-seq2/chenxi/PBMC/annotate/bed/"

# run twice with this keyword: Rscript path/to/this/file.R
keyword="DB2"
#keyword="DB3"

dt=read.table( sprintf("%sc02_distance.%s.txt", outputRoot, keyword), header = T, sep = "\t")
dim(dt)
head(dt)

#### filter
dim(dt)
dt2=dt[which(dt$DBdist> -1e2 & dt$DBdist < 1e2),]
dim(dt2)

pdf( paste0(outputRoot, sprintf("c02_Distance_to_polyA_%s.pdf", keyword) ), width=3.2, height=3.2, useDingbats = F)
par(mar=c(4,3,2,1))
# fig1
hist(dt2$DBdist, n=100, main="CD4+ T cell", xlab=paste0("Distance(bp) to polyA_", keyword), mgp=c(2,1,0), col="red", border = NA)
# fig2
plot(density(dt2$DBdist, bw=1), main="CD4+ T cell", xlab=paste0("Distance(bp) to polyA_", keyword), 
     #xlim=c(-1e5, 1e5),
     mgp=c(2,1,0), col="red", lwd=2)
# fig3
hist(dt$DBdist, n=100, main="All", xlab=paste0("Distance(bp) to polyA_", keyword))
dev.off()
