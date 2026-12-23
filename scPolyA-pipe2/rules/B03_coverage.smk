rule extract_small_bam:
	input: "B01_STAR_solo/{sample}_Aligned.sortedByCoord.out.bam"
	output: "B01_STAR_solo/sample_bam/{sample}_{scb}.bam"
	log: "B01_STAR_solo/sample_bam/logs/{sample}_{scb}.bam.log"
	params: outdir="B01_STAR_solo/sample_bam/{sample}"
	shell: "python3 {ScriptPath}scripts/extractBam_by_cb.py -I {input} -O {params.outdir} -m tag -c {wildcards.scb} >{log} 2>&1"

rule B_bam_index:
	input: "{sample}.bam"
	output:"{sample}.bam.bai"
	log:"{sample}.bam.bai.log"
	threads: 20
	shell: "samtools index -@ {threads} {input} >{log} 2>&1"


rule mapped_reads_coverage:
	input: "B01_STAR_solo/sample_bam/{sample}_{scb}.bam", "B01_STAR_solo/sample_bam/{sample}_{scb}.bam.bai"
	output: "B01_STAR_solo/sample_bam/coverage/{sample}_{scb}.geneBodyCoverage.curves.pdf"
	log: "B01_STAR_solo/sample_bam/coverage/{sample}_{scb}.geneBodyCoverage.curves.pdf.log"
	params: dir="B01_STAR_solo/sample_bam/coverage/{sample}_{scb}"
	shell: "geneBody_coverage.py -r {REF_BED} \
	-i {input} \
	-o {params.dir} >{log} 2>&1"


rule pool_mapped_coverage_data:
	input: expand("B01_STAR_solo/sample_bam/coverage/{sample}_{scb}.geneBodyCoverage.curves.pdf", sample=SI, scb=config["Random_CB"])
	output: "B01_STAR_solo/sample_bam/coverage/mappedReads.coverage.Pool.txt"
	shell: "ls B01_STAR_solo/sample_bam/coverage/*r |  while read id; do echo $id; \
		head -n 1 $id >> {output}; \
		done;"

