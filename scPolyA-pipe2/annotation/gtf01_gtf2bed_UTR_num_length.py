# Aim: UTR counts and length of each transcript
#
import re

outputRoot="/data/wangjl/scPolyA-seq2/ref/hg38/gencode/"

gtf_filename= outputRoot + "GRCh38.p13.gtf"

fr=open(gtf_filename, 'r', encoding="utf-8")
fw=open(outputRoot + "/gtf2bed/GRCh38.p13.UTR_num_length.bed", 'w', encoding="utf-8")



headers=['seqname', 'strand', 'transcript_name', 'gene_name', 'gene_type', 'transcript_support_level', 'level', 
    #'seqname', 'source', 'feature', 'start', 'end', 'score', 'strand', 'frame',
    "UTR5s", "UTR5Len", "UTR5Count", "UTR5TotalLen", 
    "UTR3s", "UTR3Len", "UTR3Count", "UTR3TotalLen"]
#index=[0, 6, -1, -1, -1, -1, -1 ]

fw.write("\t".join( headers )+"\n")




############################
# Part I: functions
############################
import datetime
def time_now():#return time
    curr_time = datetime.datetime.now()
    return curr_time.strftime("%c")
# print( "[%s] Start Analysis ..." % time_now() )


def getTransName(str2):
    #attributes=str2.strip(";")
    #return attributes.split('transcript_name "')[1].split('"')[0]
    attributes=re.split(";\s", str2.strip(";"))
    # to key and values
    dict1={}
    for j in range(len(attributes)):
        ele=re.split("\s", attributes[j])
        k=ele[0]
        v=re.sub("\"", "", ele[1])
        dict1[k]=v
    return dict1



# get info from CDS arr of one transcript
def processStore(rowArr):
    n = len(rowArr)

    #1. test if no UTR
    haveUTR=0
    for i in range(n):
        if rowArr[i][2]=="UTR":
            haveUTR=1
            break
    # if no UTR, return empty array
    if haveUTR==0:
        return []

    #2. if have UTR, get strand
    fields=rowArr[0]
    strand=fields[6]

    attrDB = getTransName(fields[8])

    #'seqname', 'strand', 'transcript_name', 'gene_name', 'gene_type', 'transcript_support_level', 'level', 
    results=[fields[0], fields[6],
             attrDB.get("transcript_name", ""),
             attrDB.get("gene_name", ""),
             attrDB.get("gene_type", ""),
             attrDB.get("transcript_support_level", ""),
             attrDB.get("level", "") ]

    #3. get start
    CDSarr=[]
    start_codon=-1
    stop_codon=-1
    for i in range(n):
        fields=rowArr[i]
        feature_type = fields[2]
        # 记录 CDS 的起始和结束位置
        if feature_type == "start_codon" and start_codon!=-1:
            start_codon = int(fields[3]) if strand=="+" else int(fields[4])
        elif feature_type == "stop_codon" and stop_codon!=-1:
            stop_codon = int(fields[3]) if strand=="+" else int(fields[4])
        if feature_type == "CDS":
            CDSarr.append(fields)
    # use CDS to determine
    #if start_codon==-1 or stop_codon==-1:
        #print("\t>>start_codon=%d, stop_codon=%d, len(CDSarr)=%d" % (start_codon, stop_codon, len(CDSarr) ))
    if -1==start_codon:
        if len(CDSarr)>0:
            if strand=="+":
                start_codon = int(CDSarr[0][3])
            else:
                start_codon = int(CDSarr[0][4])
        #print("CDSarr: start_coden=", start_codon)
    if -1==stop_codon:
        if len(CDSarr)>0:
            if strand=="+":
                stop_codon = int(CDSarr[-1][4])+1
            else:
                stop_codon = int(CDSarr[-1][3])-1
        #print("CDSarr: stop_codon=", stop_codon)
    # if not found CDS
    if -1==start_codon:
        start_codon = -float('inf') if strand=="+" else float("inf")
        print(">at last: start_coden=", start_codon, ", trans=", attrDB.get("transcript_name", "") )
    if -1==stop_codon:
        stop_codon = float('inf') if strand=="+" else -float("inf")
        print(">at last: stop_codon=", stop_codon, ", trans=", attrDB.get("transcript_name", "") )

    #4. for UTR
    UTR5s=[] #string "start-end"
    UTR3s=[]
    utr5Arr=[] #int end-start
    utr3Arr=[]
    for i in range(n):
        fields=rowArr[i]
        feature_type = fields[2]
        if feature_type != "UTR":
            continue
        start = int(fields[3])
        end = int(fields[4])
        if ( (strand == "+") &  (end <= start_codon) )  |  ( (strand == "-") &  (start >= start_codon) ):
            utr5Arr.append( end-start+1 )
            UTR5s.append( "%d-%d" % (start, end) )
        elif ( (strand == "+") &  (start >= stop_codon) )  |  ( (strand == "-") &  (end <= stop_codon) ):
            utr3Arr.append( end-start+1 )
            UTR3s.append( "%d-%d" % (start, end) )
        else:
            print(">> not UTR5 or UTR3:(%d, %d)" % (start_codon, stop_codon), fields)

    #5. output
    UTR5s=",".join(UTR5s)
    UTR3s=",".join(UTR3s)

    UTR5Len=",".join([str(i) for i in utr5Arr])
    UTR3Len=",".join([str(i) for i in utr3Arr])
    
    UTR5Count = str(len(utr5Arr))
    UTR3Count = str(len(utr3Arr))

    UTR5TotalLen = str(sum(utr5Arr))
    UTR3TotalLen = str(sum(utr3Arr))

    arr= results + [UTR5s, UTR5Len, UTR5Count, UTR5TotalLen, 
                      UTR3s, UTR3Len, UTR3Count, UTR3TotalLen]
    #print(">>arr=", arr)
    return arr





############################
# Main part
############################
transcript_name=""
rowStore=[]
i=0
j=0
while True:
    lineR=fr.readline()
    if not lineR:
        break
    if lineR.startswith("#"):
        continue

    # line to array
    line=lineR.strip()
    fields=re.split("\t", line)

    if fields[2] not in ["transcript", "UTR", "start_codon", "stop_codon", "CDS"]:
        continue

    i+=1
    if i==1:
        continue #header

    if i%1e5==0:
        print("[%s] row %d" % (time_now(), i) ) # total: 5e5
    if i>3e4:
        #break
        pass

    attrDB = getTransName(fields[8])

    # first row
    if transcript_name=="":
        transcript_name=attrDB.get("transcript_name")
    
    # if trans switch
    if attrDB.get("transcript_name") != transcript_name:
        j+=1
        #1. get info
        results = processStore(rowStore)
        #2. save to files
        if len(results)>0:
            fw.write("\t".join(results)+"\n")

        #3. for next transcript
        transcript_name = attrDB.get("transcript_name")
        rowStore=[]
    
    # put to exon store
    rowStore.append(fields)

    #print('[%d] %s' % (i, result) )

if 0!=len(rowStore):
    #1. get info
    print(">> process the last not empty store, len=", len(rowStore))
    results = processStore(rowStore)
    #2. save to files
    if len(results)>0:
        fw.write("\t".join(results)+"\n")

fr.close()
fw.close()

print("end. i=", i, ", j=",j)