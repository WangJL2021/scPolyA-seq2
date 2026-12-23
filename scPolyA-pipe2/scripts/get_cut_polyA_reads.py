# input fq.gz, output fq of polyA read file
import argparse
parser = argparse.ArgumentParser(description='Get polyA reads and cut out polyA sequence.')
parser.add_argument('--input', '-I', help='input filename, fq.gz, required', required=True)
parser.add_argument('--output', '-O', help='output filename, fq.gz, required', required=True)
args = parser.parse_args()

# get params
inputFile=args.input
outputFile=args.output

import time, re
import gzip

def now():
    import time
    return "["+time.strftime("%Y/%m/%d-%H:%M:%S", time.localtime()) +"]"
#now()


def getPolyAReadCutA(inputFile, outputFile):
    print( "Function: Get polyA reads and trim polyA tail. \nVersion: 1.1 can output gz file\nparams: -I %s -O %s \n" % (inputFile, outputFile) )

    fr=gzip.open(inputFile,"rb")
    fw10A=gzip.open(outputFile, 'wb')

    i=0 #all lines
    j=0
    
    fastq=[] #fq file: 4 lines
    tag="" #a tag every 4 lines
    start=time.time()
    
    while True:
        lineR=fr.readline().decode()
        if not lineR:
            break
        #print('read line is:', lineR)
    
        i+=1

        if i% 1e7==0:
            print( now(),"line "+ str(i)," | ", round(time.time()-start,2),"seconds elapsed.")

        line=lineR.strip()
        fastq.append(lineR)

        #tag according to line 2
        if i%4==2:
            haveA10=re.search("A{10,}",line)
            haveA6=re.search("A{6,}$",line)
            #
            if haveA10:
                tag="10A"
            elif haveA6:
                tag="Tail6A"
            else:
                tag="Other"

        #print according to tag at line 4
        if i%4==0:
            if tag=="10A" and (haveA10.span()[0]>10):
                fastq[1]=fastq[1].strip()[0: haveA10.span()[0] ]+"\n"
                fastq[3]=fastq[3].strip()[0: haveA10.span()[0] ]+"\n"
                for item in fastq:
                    fw10A.write( item.encode() )
            elif tag=="Tail6A" and (haveA6.span()[0]>10):
                fastq[1]=fastq[1].strip()[0: haveA6.span()[0] ]+"\n"
                fastq[3]=fastq[3].strip()[0: haveA6.span()[0] ]+"\n"
                for item in fastq:
                    fw10A.write( item.encode() )
            else:
                j+=1

             #clean
            fastq=[]
            
    fr.close()
    fw10A.close()
    t=int(i/4)
    ratio= round( (t-j)/t *100, 2 );
    print("Reads: total="+ str(t) + ", discard="+ str(j) + ", polyA reads:"+ str(t-j) + "(%s%%)" % str(ratio) )
    return 0;


if __name__=="__main__":
    getPolyAReadCutA(inputFile, outputFile)

