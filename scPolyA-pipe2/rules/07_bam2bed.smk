rule merge_bam:    
    input: expand("06_dedup/{sample}_{cb}.dedup.bam", sample=SI, cb=CBS)
	output: "07_merged/merged.bam"
	threads:10
	shell:"samtools merge -@ {threads} {output} {input}"

# manual steps later: merge samples
rule sort:
	input:"07_merged/merged.bam"
	output:"07_merged/merged.sort.bam"
	threads: 10
	shell:"samtools sort -@ {threads} -o {output} {input}"

rule bam2bed:
	input:"07_merged/merged.sort.bam", "07_merged/merged.sort.bam.bai"
	output: "07_merged/merged.sort.bed"
	shell: "bedtools bamtobed -i {input[0]} > {output}"