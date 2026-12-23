# v0.2 add --outFilterMatchNminOverLread 0.13 --outFilterScoreMinOverLread 0.13
# v0.3 add filter rule

rule map_STAR:
	input: "03_cutPolyA_reads/{sample}_polyA_reads.fq.gz"
	output: "04_map/{sample}_polyA_Aligned.sortedByCoord.out.bam"
	log: "04_map/{sample}_polyA_Aligned.sortedByCoord.out.bam.log"
	threads: 40
	params: index=STAR_INDEX, prefix="04_map/{sample}_polyA_"
	shell: "STAR --runThreadN {threads} \
     --genomeDir {params.index}\
     --readFilesIn {input} \
     --readFilesCommand zcat \
     --outSAMtype BAM SortedByCoordinate \
     --outFilterMatchNminOverLread 0.13 --outFilterScoreMinOverLread 0.13 \
	 --outFileNamePrefix {params.prefix} >{log} 2>&1"

# no use rule.
"""
rule map_bam_index____X:
	input: "04_map/{sample}_polyA_Aligned.sortedByCoord.out.bam"
	output:"04_map/{sample}_polyA_Aligned.sortedByCoord.out.bam.bai_back"
	log:"04_map/{sample}_polyA_Aligned.sortedByCoord.out.bam.bai.log"
	threads: 20
	shell: "samtools index -@ {threads} {input} >{log} 2>&1"
"""


rule filter_bam:
    input:  "04_map/{sample}_polyA_Aligned.sortedByCoord.out.bam"
    output: "04_map/{sample}_polyA_Aligned.sortedByCoord.filtered.bam"
    log:    "04_map/{sample}_polyA_Aligned.sortedByCoord.filtered.bam.log"
    threads: 20
    params: subset="chr10" if debug==True else ""
    #delete the chr10 when in product mode!
    shell: "samtools view -@ {threads} -q 255 -F 2820 \
        -o {output} {input} {params.subset} \
        >{log} 2>&1"