rule dedup_bam_umi_tools:
    input: "05_split_bam/{sample}_{cb}.bam", "05_split_bam/{sample}_{cb}.bam.bai"
    output: 
        "06_dedup/{sample}_{cb}.dedup.bam",
        "06_dedup/tsv/{sample}_{cb}_per_umi_per_position.tsv"
    params: stats="06_dedup/tsv/{sample}_{cb}"
    log: "06_dedup/log/{sample}_{cb}.bam.log"
    shell: "umi_tools dedup -I {input[0]} \
        --output-stats={params.stats} \
        -S {output[0]} \
        --extract-umi-method=tag --umi-tag=UB  --cell-tag=CB \
        --per-cell \
        --method directional >{log} 2>&1"


rule dedup_stat:
	input: expand("06_dedup/{sample}_{cb}.dedup.bam.bai", sample=SI, cb=CBS)
	output: "06_dedup/counts.txt"
	log: "06_dedup/counts.txt.log"
	params: sample=SI
	shell: "cat raw/cell_barcode.txt | while read id; do \
		line=`samtools view 06_dedup/{params.sample}_$id.dedup.bam | wc -l`; \
		echo $id $line >> 06_dedup/counts.txt; \
		done; >{log} 2>&1"

rule featureCounts:
	input: expand("06_dedup/{sample}_{cb}.dedup.bam.bai", sample=SI, cb=CBS)
	output: "06_dedup/feature.counts"
	log: "06_dedup/feature.counts.log"
	params: gtf=GTF
	threads: 5
	shell: "featureCounts -T {threads} -t exon -g gene_name -a {params.gtf} -o {output} 06_dedup/*.dedup.bam >{log} 2>&1"
