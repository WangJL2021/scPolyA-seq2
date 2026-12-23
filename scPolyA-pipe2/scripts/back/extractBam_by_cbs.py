import pysam
import re, time

# 1.settings
import argparse
parser = argparse.ArgumentParser(description='Split bam file by cell barcode.')
parser.add_argument('--input', '-I', help='input filename, bam format, required', required=True)
parser.add_argument('--outputDir', '-O', help='output dir, required', required=True)
parser.add_argument('--cb', '-c', help='Cell barcode file, one cb one line, required', required=True)
args = parser.parse_args()

inputFile=args.input
cbFile=args.cb
outputDir=args.outputDir

# test
# python3 xx.py -I 04_map/S3_polyA_Aligned.sortedByCoord.out.bam -O 05_cb_bam -c raw/cell_barcode.txt


def now():
    return time.strftime("%Y-%m-%d %H:%M:%S", time.localtime())


# 2.open files
samfile = pysam.AlignmentFile(inputFile, "rb")
outputFiles={}

# get cell barcodes
def get_cbs(filename):
    fr=open(filename)
    cbs=[]
    for i in fr:
        cbs.append(i.strip())
    fr.close()
    return cbs;
cbs=get_cbs(cbFile)
print("cell barcode number: ", len(cbs))

# open file for each cb
for cb in cbs:
    samOut=pysam.AlignmentFile(outputDir+cb+".cb.bam", "wb",template=samfile)
    outputFiles[cb]=samOut

samDup=pysam.AlignmentFile(outputDir+"UMI_duplicate.bam", "wb",template=samfile)

# 3.every line
i=0 #all lines
j=0 #uniq UMI
umisets={} # cb:[umi1, umi2, ...]
print( "[%s]" % now(), " Processing line: 1")
for line in samfile:
    i=i+1
    if i%1e7==0:
        print( "[%s]" % now(), " Processing line:",i/1e7, " * 1e7")
    
    arr=re.split("_", line.qname)
    cb=arr[-2]
    UMI=arr[-1]
    
    if cb not in umisets:
        umisets[cb]=[]
    
    if UMI not in umisets[cb]:
        umisets[cb].append(UMI)
        outputFiles[cb].write(line)
        j+=1
    else:
        samDup.write(line)
        

# 10.close file
samfile.close()
samDup.close()
for cb in cbs:
    outputFiles[cb].close()

print("==end== total:%d, uniq:%d, duplicate:%d" % (i,j, i-j) )
