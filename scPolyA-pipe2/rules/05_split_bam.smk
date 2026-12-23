# add log
# v0.2 use samtools instead of py

# not use this now.
"""
rule split_bam_back:
	input: "04_map/{sample}_polyA_Aligned.sortedByCoord.filtered.bam-back"
	output: "05_split_bam/{sample}_{cb}.bam-back"
	params: ScriptPath=ScriptPath, outdir="05_split_bam/{sample}"
	log: "05_split_bam/logs/{sample}_{cb}.bam.log"
	shell: "python3 {params.ScriptPath}scripts/extractBam_by_cb.py -I {input} -O {params.outdir} --cb {wildcards.cb} >{log} 2>&1"
"""

rule add_cb_ub_tags:
	input: "04_map/{sample}_polyA_Aligned.sortedByCoord.filtered.bam", "04_map/{sample}_polyA_Aligned.sortedByCoord.filtered.bam.bai"
	output:  "04_map/{sample}_polyA_Aligned.sortedByCoord.filtered.addCBUB.bam"
	params:ScriptPath=ScriptPath
	log: "04_map/{sample}_polyA_Aligned.sortedByCoord.filtered.addCBUB.bam.log"
	shell: "python3 {params.ScriptPath}scripts/add_cb_ub_tag_to_bam_from_qname.py -I {input[0]} -O {output} >{log} 2>&1"


rule split_bam:
    input: "04_map/{sample}_polyA_Aligned.sortedByCoord.filtered.addCBUB.bam", "04_map/{sample}_polyA_Aligned.sortedByCoord.filtered.addCBUB.bam.bai"
    output: "05_split_bam/{sample}_{cb}.bam"
    log: "05_split_bam/log/{sample}_{cb}.bam.log"
    threads: 2
    shell: "samtools view -@ {threads} -D CB:01_fq_cb/cbs/{wildcards.cb}.txt \
        -o {output} {input[0]} >{log} 2>&1"

rule split_stat:
	input: expand("05_split_bam/{sample}_{cb}.bam.bai", sample=SI, cb=CBS)
	output: "05_split_bam/counts.txt"
	log: "05_split_bam/counts.txt.log"
	params: sample=SI
	shell: "cat raw/cell_barcode.txt | while read id; do \
		line=`samtools view 05_split_bam/{params.sample}_$id.bam | wc -l`; \
		echo $id $line >> 05_split_bam/counts.txt; \
		done; >{log} 2>&1"

