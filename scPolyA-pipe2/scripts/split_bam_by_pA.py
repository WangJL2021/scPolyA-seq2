# v0.1
# v0.2 change line.seq to line.get_forward_sequence()
import argparse, os
parser = argparse.ArgumentParser(description='Split bam by pA or nonpA')
parser.add_argument('--input', '-I', help='input filename, bam format, required', required=True)
parser.add_argument('--output', '-O', help='output filename, bam format, save pA reads, required', required=True)
parser.add_argument('--output2', '-O2', help='output filename, bam format, save non-pA reads, required', required=True)

args = parser.parse_args()

# get params
inputFile=args.input
outputFile1=args.output
outputFile2=args.output2


if (not inputFile.endswith(".bam"))  or  (not outputFile1.endswith(".bam")) or (not outputFile2.endswith(".bam")):
    raise Exception("Input file and output files must be .bam!")


if not os.path.exists(inputFile):
    raise Exception("Input file not exist:" + inputFile)

if os.path.exists(outputFile1):
    raise Exception("Output file already exist:" + outputFile1)

if os.path.exists(outputFile2):
    raise Exception("Output file2 already exist:" + outputFile2)


# part II
import pysam,re

def split_bam_by_pA(inputFile, outputFile1, outputFile2):
    print( "Function: split_bam_by_pA. \nVersion 0.1 work now\nparams: -I %s -O %s -O2 %s\n" % (inputFile, outputFile1, outputFile2) )
    
    samfile = pysam.AlignmentFile(inputFile, "rb")

    samOut1=pysam.AlignmentFile( outputFile1, "wb",template=samfile)
    samOut2=pysam.AlignmentFile( outputFile2, "wb",template=samfile)
    
    i=0; #total
    j=0; #pA reads
    for line in samfile:
        sequence=line.get_forward_sequence()
        # sequence=line.seq
        rs1=re.search( "A{10,}", sequence);
        rs2=re.search( "A{6,}$", sequence);
        i+=1
        if (rs1!=None) or (rs2!=None):
            samOut1.write(line)
            j+=1
        else:
            samOut2.write(line)

    samfile.close()
    samOut1.close()
    samOut2.close()
    print(f"total:{i}, pA_reads:{j}, pA_pct:{ round(j/i*100, 2)}")
    return 0;

split_bam_by_pA(inputFile, outputFile1, outputFile2)
