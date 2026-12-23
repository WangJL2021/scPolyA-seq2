# Aim: using exon.bed, calc exon number & length, intron length per transcript
#
import re

outputRoot="/data/wangjl/scPolyA-seq2/ref/hg38/gencode/"

gtf_filename_bed= outputRoot + "gtf2bed/GRCh38.p13.exons.bed"

fr=open(gtf_filename_bed, 'r', encoding="utf-8")
fw=open(outputRoot + "/gtf2bed/GRCh38.p13.exon_intron_length.bed", 'w', encoding="utf-8")

knownKeys=['gene_id', 'transcript_id', 'gene_type', 'gene_name', 'transcript_type', 'transcript_name',
           'exon_number', 'exon_id', 
           'level', 'transcript_support_level', 'havana_transcript', 'protein_id', 'ccdsid',
           'hgnc_id', 'havana_gene', 'ont', 'tag']
old_headers = ['seqname', 'source', 'feature', 'start', 'end', 'score', 'strand', 'frame']+knownKeys

# new headers
new_headers = [ #'seqname', 'strand', 'transcript_name', 'gene_name', 'gene_type', 'transcript_support_level', 'level', 
           'exons', 'exonNum', 'exonLen', 'intronLen', 'avgExonLen', 'avgIntronLen']
# the index to keep in raw header
keepIndex=[0,6,13,11,10,17,16]

fw.write("\t".join( [old_headers[i] for i in keepIndex] +  new_headers)+"\n")


############################
# Part I: functions
############################
import datetime
def time_now():#return time
    curr_time = datetime.datetime.now()
    return curr_time.strftime("%c")
# print( "[%s] Start Analysis ..." % time_now() )

# get info from exons of one transcript
def processExons(exonsArr):
    if 0==len(exonsArr):
        return []
    # print("arr len=", len(exonsArr[0])) 25 cols
    exonNum=len(exonsArr)
    fields=exonsArr[0]
    results=[fields[i] for i in keepIndex]
    
    strand=fields[6]
    exons=[]
    exonLen=[]
    intronLen=[]
    #
    previous_end=None

    for i in range(exonNum):
        fields=exonsArr[i]
        #print(i, fields[14], fields)
        start = int(fields[3])
        end = int(fields[4])

        exons.append( "%d-%d" % (start, end) )
        # exon length
        exonLen.append(end-start+1)
        # intron length
        if exonNum>1 and previous_end is not None:
            if strand == "+":
                # 正链：内含子长度 = 当前外显子的起始位置 - 前一个外显子的结束位置 - 1
                intron_length = start - previous_end - 1
            else:
                # 负链：内含子长度 = 前一个外显子的起始位置 - 当前外显子的结束位置 - 1
                intron_length = previous_end - end - 1
            if intron_length<0:
                print(">Error: ", i, exonNum, exonsArr[i], previous_end)
            intronLen.append(intron_length)
        
        # update last end
        if strand == '+':
            previous_end = end
        else:
            previous_end = start
    # avg
    avgExonLen = sum(exonLen) / len(exonLen) if len(exonLen) > 0 else 0
    avgIntronLen = sum(intronLen) / len(intronLen) if len(intronLen) > 0 else 0

    # to str
    exons=",".join(exons)
    exonLen=",".join([str(i) for i in exonLen])
    intronLen=",".join([str(i) for i in intronLen])

    return results + [exons, str(exonNum), exonLen, intronLen, str(avgExonLen), str(avgIntronLen) ]
    #return results + [exons, exonNum, exonLen, intronLen, avgExonLen, avgIntronLen]


############################
# Main part
############################
transcript_name=""
exonStore=[]
i=0
j=0
while True:
    lineR=fr.readline()
    if not lineR:
        break

    # line to array
    line=lineR.strip()
    fields=re.split("\t", line)

    i+=1
    if i==1:
        continue #header

    if i%1e5==0:
        print( "[%s] row %d" % (time_now(), i) )
    if i>22:
        #break
        pass

    # first row
    if transcript_name=="":
        transcript_name=fields[13]
    
    # if trans switch
    if fields[13] != transcript_name:
        j+=1
        #1. get info
        results = processExons(exonStore)
        #2. save to files
        fw.write("\t".join(results)+"\n")

        #3. for next transcript
        transcript_name=fields[13]
        exonStore=[]
    
    # put to exon store
    exonStore.append(fields)

    #print('[%d] %s' % (i, result) )

if 0!=len(exonStore):
    #1. get info
    print(">> process the last not empty store, len=", len(exonStore))
    results = processExons(exonStore)
    #2. save to files
    fw.write("\t".join(results)+"\n")

fr.close()
fw.close()

print("end. i=", i, ", j=", j)