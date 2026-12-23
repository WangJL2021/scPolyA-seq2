# Aim: CDS total length of each transcript
#
import re

outputRoot="/data/wangjl/scPolyA-seq2/ref/hg38/gencode/"

gtf_filename_bed= outputRoot + "gtf2bed/GRCh38.p13.CDSs.bed"

fr=open(gtf_filename_bed, 'r', encoding="utf-8")
fw=open(outputRoot + "/gtf2bed/GRCh38.p13.CDS_length.bed", 'w', encoding="utf-8")

knownKeys=['gene_id', 'transcript_id', 'gene_type', 'gene_name', 'transcript_type', 'transcript_name',
           'exon_number', 'exon_id', 
           'level', 'transcript_support_level', 'havana_transcript', 'protein_id', 'ccdsid',
           'hgnc_id', 'havana_gene', 'ont', 'tag']

old_headers=['seqname', 'source', 'feature', 'start', 'end', 'score', 'strand', 'frame']+knownKeys

new_headers=['CDSs', 'cdsNum', 'cdsLen', 'cdsTotal']
# the index to keep in raw header
keepIndex=[0,6,13,11,10,17,16]

fw.write("\t".join( [old_headers[i] for i in keepIndex] +  new_headers )+"\n")




############################
# Part I: functions
############################
import datetime
def time_now():#return time
    curr_time = datetime.datetime.now()
    return curr_time.strftime("%c")
# print( "[%s] Start Analysis ..." % time_now() )

# get info from CDS arr of one transcript
def processCdss(cdsArr):
    cdsNum = len(cdsArr)
    fields=cdsArr[0]
    results=[fields[i] for i in keepIndex]

    CDSs=[]
    cdsLen=[]

    for i in range(cdsNum):
        fields=cdsArr[i]
        #print(i, fields[14], fields)
        start = int(fields[3])
        end = int(fields[4])

        CDSs.append( "%d-%d" % (start, end) )
        cdsLen.append( end - start + 1 )

    cdsTotalLen = sum(cdsLen)

    # to str
    CDSs=",".join(CDSs)
    cdsLen=",".join([str(i) for i in cdsLen])

    return results + [CDSs, str(cdsNum), cdsLen, str(cdsTotalLen)]



############################
# Main part
############################
transcript_name=""
cdsStore=[]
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
    
    if i>20:
        #break
        pass

    # first row
    if transcript_name=="":
        transcript_name=fields[13]
    
    # if trans switch
    if fields[13] != transcript_name:
        j+=1
        #1. get info
        results = processCdss(cdsStore)
        #2. save to files
        fw.write("\t".join(results)+"\n")

        #3. for next transcript
        transcript_name=fields[13]
        cdsStore=[]
    
    # put to exon store
    cdsStore.append(fields)

    #print('[%d] %s' % (i, result) )

if 0!=len(cdsStore):
    #1. get info
    print(">> process the last not empty store, len=", len(cdsStore))
    results = processCdss(cdsStore)
    #2. save to files
    fw.write("\t".join(results)+"\n")

fr.close()
fw.close()

print("end. ", i)