# input fq.gz, output fq of polyA read file
#v1.2, also save none pA reads; if > 10 bp
import argparse
parser = argparse.ArgumentParser(description='Get polyA reads and cut out polyA sequence.')
parser.add_argument('--input', '-I', help='input filename, fq.gz, required', required=True)
parser.add_argument('--output', '-O', help='output pA filename, fq.gz, required', required=True)
parser.add_argument('--output2', '-O2', help='output none-pA filename, fq.gz, required', required=True)
args = parser.parse_args()

# get params
inputFile=args.input
outputFile=args.output
outputFile2=args.output2

import time, re
import gzip

def now():
    import time
    return "["+time.strftime("%Y/%m/%d-%H:%M:%S", time.localtime()) +"]"
#now()


def getPolyAReadCutA(inputFile, outputFile, outputFile2):
    print( "Function: Get polyA reads and trim polyA tail. \nVersion 1.1 can output gz file \
\nVersion 1.2 can save none pA reads\nparams: -I %s -O %s -O2 %s \n" % (inputFile, outputFile, outputFile2) )

    fr=gzip.open(inputFile,"rb")
    fw10A=gzip.open(outputFile, 'wb')
    fwNone=gzip.open(outputFile2, 'wb')

    i=0 #all lines
    j=0 #non-pA reads + discard 
    jd=0; #discard
    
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
            elif tag=="Other" and len(fastq[1])>10:
                fastq[1]=fastq[1].strip()+"\n"
                fastq[3]=fastq[3].strip()+"\n"
                j+=1;
                for item in fastq:
                    fwNone.write( item.encode() )
            else:
                jd+=1; j+=1;

             #clean
            fastq=[]
            
    fr.close()
    fw10A.close()
    fwNone.close()

    t=int(i/4)
    ratio= round( (t-j)/t *100, 2 );
    print("Reads total="+ str(t) + ": nonepA: "+ str(j-jd) + ", pAreads: "+ str(t-j) + "(%s%%)" % str(ratio) + ", discard: "+ str(jd) )
    return 0;


if __name__=="__main__":
    getPolyAReadCutA(inputFile, outputFile, outputFile2)

