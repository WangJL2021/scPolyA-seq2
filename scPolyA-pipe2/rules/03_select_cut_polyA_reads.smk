rule select_cut_polyA_reads:
	#input: "02_trim/{sample}_extracted_trimmed.fq.gz"
	input: "01_fq_cb/{sample}_extracted.fastq.gz"
	output: "03_cutPolyA_reads/{sample}_polyA_reads.fq.gz", "03_cutPolyA_reads/{sample}_nonpolyA_reads.fq.gz", 
	params: ScriptPath
	log: "03_cutPolyA_reads/{sample}_polyA_reads.fq.gz.log"
	#shell: "python3 {params}scripts/get_cut_polyA_reads.py -I {input}  -O {output} >{log} 2>&1"
	shell: "python3 {params}scripts/get_cut_polyA_reads2.py -I {input}  -O {output[0]} -O2 {output[1]} >{log} 2>&1"


rule QC_after_trim_polyA:
	input: "03_cutPolyA_reads/{sample}_polyA_reads.fq.gz"
	output: "03_cutPolyA_reads/QC/{sample}_polyA_reads_fastqc.html"
	params: output_dir="03_cutPolyA_reads/QC"
	threads: 50
	log: "03_cutPolyA_reads/QC/{sample}_polyA_reads_fastqc.html.log"
	shell: "fastqc -t {threads} {input} -o {params.output_dir} >{log} 2>&1"
