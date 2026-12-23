# best to set threads 4, no more, according to trim_galore help

rule trim_adapter:
	input: "01_fq_cb/{sample}_extracted.fastq.gz"
	output: "02_trim/{sample}_extracted_trimmed.fq.gz"
	params: output_dir="02_trim/"
	threads: 4
	log: "02_trim/{sample}_extracted_trimmed.fq.gz.log"
	shell: "trim_galore --quality 25 --phred33 --stringency 3 --length 10 --gzip \
		--fastqc_args \"-t {threads} -o {params.output_dir}QC/\" \
		--cores {threads} \
		--output_dir {params.output_dir} {input}  >{log} 2>&1"
