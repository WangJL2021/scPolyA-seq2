myArgs<-commandArgs(TRUE)
if(length(myArgs)!=2){
  stop("Must provide 2 parameters: [input dir] and [output file name]");
}

#dir.mt="/home/wangjl/data/chenxi/batch0/S3/B01_STAR_solo/S3_Solo.out/Gene/raw/"
dir.mt=myArgs[1]
outputfile=myArgs[2]

if(!dir.exists(dir.mt)){
  stop("input dir not exists!")
}
if(file.exists(outputfile)){
  warning("output file exists, and will overwrite it!")
}

get_nGene_nCount=function(dir.mt){
  file.mt=paste0(dir.mt, "matrix.mtx")
  file.cb=paste0(dir.mt, "barcodes.tsv")
  if(!file.exists(file.mt)){
    stop("Matrix.mtx file missing!")
  }
  if(!file.exists(file.cb)){
    stop("barcodes.tsv file missing!")
  }
  
  df1=Matrix::readMM( file.mt )
  #
  cell.barcodes <- readLines(con = file.cb )
  colnames(df1)=cell.barcodes
  
  #
  data.frame(
    cb=cell.barcodes,
    nGene=apply(df1, 2, function(x){ sum( x>0)}),
    nCount=apply(df1, 2, sum)
  )
}

df2=get_nGene_nCount(dir.mt)
write.table(df2, outputfile, quote=F, row.names=F)
