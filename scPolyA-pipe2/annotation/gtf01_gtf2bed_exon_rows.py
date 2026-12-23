# Aim: exon rows to bed format, with header
# v2: update dict1['tag']=""
import re

outputRoot="/data/wangjl/scPolyA-seq2/ref/hg38/gencode/"

gtf_filename= outputRoot + "GRCh38.p13.gtf"

fr=open(gtf_filename, 'r', encoding="utf-8")
fw=open(outputRoot + "/gtf2bed/GRCh38.p13.exons.bed", 'w', encoding="utf-8")

knownKeys=['gene_id', 'transcript_id', 'gene_type', 'gene_name', 'transcript_type', 'transcript_name',
           'exon_number', 'exon_id', 
           'level', 'transcript_support_level', 'havana_transcript', 'protein_id', 'ccdsid',
           'hgnc_id', 'havana_gene', 'ont', 'tag']


fw.write("\t".join(['seqname', 'source', 'feature', 'start', 'end', 'score', 'strand', 'frame']+knownKeys)+"\n")

i=0
while True:
    lineR=fr.readline()
    if not lineR:
        break
    if lineR.startswith("#"):
        continue

    # line to array
    line=lineR.strip()
    fields=re.split("\t", line)

    if fields[2] != "exon":
        continue

    i+=1
    if i>5000:
        #break
        pass

    # output var
    result=fields[0:8]
    #print(result)

    # split 9th col
    attributes=re.split(";\s", fields[8].strip(";"))
    
    # to key and values
    dict1={}
    dict1['tag']=""

    for j in range(len(attributes)):
        ele=re.split("\s", attributes[j])
        k=ele[0]
        v=re.sub("\"", "", ele[1])

        if k=="tag":
            dict1['tag'] += v+"; "
        else:
            dict1[k]=v

        #print("\t",k, v)

        # if there are new tags, print to stdout
        if k not in knownKeys:
            print("\t new Key: k=",k, ", v=", v)
    #print("\t", dict1)

    # dict to arr
    for ele in knownKeys:
        result.append( dict1.get(ele, "") )

    #print('[%d] %s' % (i, result) )
    fw.write("\t".join(result)+"\n")

fr.close()
fw.close()

print("end. ", i)