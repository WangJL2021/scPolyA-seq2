import sys
import time, re
import pysam
import os

if len(sys.argv)<1:
    raise Exception("Must provice a bam file name!")

fileName=sys.argv[1]

if not os.path.exists(fileName):
    raise Exception("Input bam file not exist!")

def get_polyA_Ratio(fName):
    samfile = pysam.AlignmentFile(fName, "rb")
    i=0
    j=0

    for line in samfile:
        i=i+1

        sequence=line.get_forward_sequence()

        rs1=re.search( "A{10,}", sequence);
        rs2=re.search( "A{6,}$", sequence);
        if (rs1!=None) or (rs2!=None):
            j+=1;
    samfile.close()
    return [i, j, round(j/i*100, 2)]
# test
#outputPath="/home/wangjl/data/chenxi/batch0/fastq/"
#get_polyA_Ratio( outputPath+"cellBam/t_TTCTGCGC.bam" )
rs= get_polyA_Ratio(fileName) 

print(fileName, round(rs[0]), rs[1], rs[2])
