# v0.1
import argparse, os
parser = argparse.ArgumentParser(description='Split bam by pA or nonpA')
parser.add_argument('--input', '-I', help='input filename, bam format, required', required=True)
parser.add_argument('--outputP', '-P', help='output filename, bam format, save reads on + strand, required', required=True)
parser.add_argument('--outputN', '-N', help='output filename, bam format, save reads on - strand, required', required=True)

args = parser.parse_args()

# get params
inputFile=args.input
outputFile1=args.outputP
outputFile2=args.outputN


if (not inputFile.endswith(".bam"))  or  (not outputFile1.endswith(".bam")) or (not outputFile2.endswith(".bam")):
    raise Exception("Input file and output files must be .bam!")


if not os.path.exists(inputFile):
    raise Exception("Input file not exist:" + inputFile)

if os.path.exists(outputFile1):
    raise Exception("Output file already exist:" + outputFile1)

if os.path.exists(outputFile2):
    raise Exception("Output file already exist:" + outputFile2)


# part II
import pysam,re

def split_bam_by_strand(inputFile, outputFile1, outputFile2):
    print( "Function: split bam by strand. \nVersion 0.1 work now\nparams: -I %s -P %s -N %s\n" % (inputFile, outputFile1, outputFile2) )
    samfile = pysam.AlignmentFile(inputFile, "rb")
    # write
    samOutPos=pysam.AlignmentFile( outputFile1, "wb", template=samfile)
    samOutNeg=pysam.AlignmentFile( outputFile2, "wb", template=samfile)
    i=0 #total
    pos=0; neg=0;
    for line in samfile:
        i+=1
        # 1. only keep reads with MAPQ==255
        if line.mapq != 255:
            continue
        # 2. split by flag
        if line.flag == 0:
            samOutPos.write(line)
            pos+=1
        elif line.flag==16:
            samOutNeg.write(line)
            neg+=1
    # close files
    samfile.close()
    samOutPos.close()
    samOutNeg.close()
    print(f"total: {i}, pos:{pos}, neg:{neg}, keep:{pos+neg}, keep_ratio:{round( (neg+pos)/i ,2)}")

if __name__ == "__main__":
    split_bam_by_strand(inputFile, outputFile1, outputFile2)
