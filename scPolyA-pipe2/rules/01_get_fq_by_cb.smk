rule umi_tools_extract:
	input: "raw/{sample}.R1.fastq.gz", "raw/{sample}.R2.fastq.gz", "raw/cell_barcode.txt"
	output: "01_fq_cb/{sample}_extracted.fastq.gz"
	log: "01_fq_cb/{sample}_extracted.fastq.gz.log"
	shell: "umi_tools extract --bc-pattern=CCCCCCCCNNNNNNNNNN \
                  --stdin {input[0]} \
                  --stdout /dev/null \
                  --read2-in {input[1]} \
                  --read2-out {output} \
                  --whitelist {input[2]} >{log} 2>&1"

rule QC_before_trim:
        input: "01_fq_cb/{sample}_extracted.fastq.gz"
        output: "01_fq_cb/QC/{sample}_extracted_fastqc.html"
        params: output_dir="01_fq_cb/QC/"
        threads: 20
        log: "01_fq_cb/QC/{sample}_extracted_fastqc.html.log"
        shell: "fastqc -t {threads} {input} -o {params.output_dir} >{log} 2>&1"
