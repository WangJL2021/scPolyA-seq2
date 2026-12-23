rule coverage:
	input: "05_split_bam/{sample}_{scb}.bam", "05_split_bam/{sample}_{scb}.bam.bai"
	output: "06_report/coverage/{sample}_{scb}.geneBodyCoverage.curves.pdf"
	log: "06_report/coverage/{sample}_{scb}.geneBodyCoverage.curves.pdf.log"
	params: dir="06_report/coverage/{sample}_{scb}"
	shell: "geneBody_coverage.py -r {REF_BED} \
	-i {input}  \
	-o {params.dir} >{log} 2>&1"


rule pool_coverage_data:
	input: expand("06_report/coverage/{sample}_{scb}.geneBodyCoverage.curves.pdf", sample=SI, scb=config["Random_CB"])
	output: "06_report/coverage/polyA.coverage.Pool.txt"
	shell: "ls 06_report/coverage/*r |  while read id; do echo $id; \
		head -n 1 $id >> {output}; \
		done;"


rule polyA_lines:
	input: expand("05_split_bam/{sample}_{cb}.bam", sample=SI, cb=CBS)
	output: "06_report/polyA_lines.stat.txt"
	run: 
		import pysam
		fw=open(output[0], 'w')
		for i in input:
			samfile = pysam.AlignmentFile(i, "rb")
			num=0
			for line in samfile:
				num+=1
			samfile.close()
			fw.write( i+"\t"+str(num)+"\n" )
		fw.close()


