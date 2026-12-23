# extract a samll bam file from a large bam file of a given cell barcode, keep the first uniq UMI only.
# v0.1 
# v0.2 add msg
# v0.3 suport star solo(cb, ub as Tag), default UMI tools output(cb, ub in col1-q.name)

import pysam
import re,time

start=time.time()
version="v0.3"

import argparse
parser = argparse.ArgumentParser(description='Extract a small bam file out of large bam file, by a cell barcode.')
parser.add_argument('--input', '-I', help='input filename, bam format, required', required=True)
parser.add_argument('--outputDir', '-O', help='output dir, required', required=True)
parser.add_argument('--cb', '-c', help='cell barcode, a string, required', required=True)
parser.add_argument('--mode', '-m', help='tag, or name(default), a string: CB UB as bam tag by STAR solo Or in the sequence name by UMI-tools', default="name")

args = parser.parse_args()

# get params
inputFile=args.input
cbOne=args.cb #"AACGGGTT"
outputFile=args.outputDir+"_"+cbOne+".bam"
mode=args.mode

if mode not in ["name", "tag"]:
    raise Exception("--mode / -m must be 'tag' or 'name'!")


def now():
    return time.strftime("%Y-%m-%d %H:%M:%S", time.localtime())

# open read and write files
samfile = pysam.AlignmentFile(inputFile,"rb")
samOut=pysam.AlignmentFile(outputFile, "wb",template=samfile)

# only keep one uniq UMI, discard others
umiset=[]

print("[%s]" % now(), "Begin extracting cell barcode:"+ cbOne, ", output file:", outputFile, "\nVersion: %s | mode: %s" % (version, mode) ) #
i=0

#n1=0
n2=0
n3=0

for line in samfile:
    i=i+1
    if i%1e7==0:
        print( "[%s]"% now(), "Processing line:",i/1e7, " * 1e7", "; unique UMI:", len(umiset))
    #if i>1000:
        #pass
        #break

    #filter 1, by number of hit | done by STAR params
    #if line.get_tag("NH")!=1:
    #    n1+=1
    #    continue;

    #filter 2, if not this cb, next
    if mode == "name":
        arr = re.split("_", line.qname)
        cb = arr[-2]
        UMI = arr[-1]
    else:
        if line.get_tag("NH") != 1:
          continue;
        if not (line.has_tag("CB")) or  not (line.has_tag("UB")):
          continue;
        cb=line.get_tag("CB")
        UMI=line.get_tag("UB")

    if cb != cbOne:
        continue;

    # filter 3, keep only one UMI per cell
    n2+=1
    if UMI in umiset:
        continue;
    
    # write lines passing 3 filters.
    n3+=1
    umiset.append(UMI)
    samOut.write(line)

#close files
samfile.close()
samOut.close()

if n2==0: #to avoid error on small set try
    n2=1;

saturation=round( (1-n3/n2)*100, 2)
last_time= round(time.time()-start, 2)

print(">>finished successfully!", last_time, "seconds\n", \
      " total lines:",i, "\n", \
#      " number of hit>1:", n1, "\n\n", \
      "\n", \
      " cell barcode: ", cbOne, "\n", \
      " total Counts in this cell:", n2, "\n", \
      " uniq UMI in this cell:", n3, "\n", \
      " saturation: %s%%" % str(saturation) )
