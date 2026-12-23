# version 0.1
# v0.2 change tu CB, UB
import time, re, os
import argparse
parser = argparse.ArgumentParser(description='Add cell barcode and UMI to bam files from qname: CB, UB.')
parser.add_argument('--input', '-I', help='input filename, .bam, required', required=True)
parser.add_argument('--output', '-O', help='output filename, another .bam, required', required=True)
args = parser.parse_args()

# get params
inputFile=args.input
outputFile=args.output

if (not inputFile.endswith(".bam")) or  (not outputFile.endswith(".bam")):
    raise Exception("Input file and output file must be .bam!")


if not os.path.exists(inputFile):
    raise Exception("Input file not exist:" + inputFile)

if os.path.exists(outputFile):
    raise Exception("Output file already exist:" + outputFile)


import pysam

def now():
    return time.strftime("[%Y-%m-%d %H:%M:%S]", time.localtime())
# now()

def addTags(input, output):
    print( "Function: add_cb_ub_tag_to_bam_from_qname. \nVersion 0.2 work now\nparams: -I %s -O %s\n" % (inputFile, outputFile) )

    # input file
    bamfile = pysam.AlignmentFile( input, "rb")
    # output file
    bamOut=pysam.AlignmentFile( output, "wb",template=bamfile)
    
    i=0
    for line in bamfile:
        i=i+1
        if i%1e7==0:
            print( now() +" Processing line:",i)
    
        # set new tags
        rs=re.split( "_", line.qname); #rs
        line.set_tag("CB", rs[1])
        line.set_tag("UB", rs[2])
        # line.get_tags()
        # save
        bamOut.write(line)
    
    bamOut.close()
    bamfile.close()
    print("total:", i);
    return 0;

if __name__=="__main__":
    addTags(inputFile, outputFile)
