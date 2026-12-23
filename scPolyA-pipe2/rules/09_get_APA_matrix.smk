# using small bed file to get APA matrix.
rule bam2bed_eachCell:
	input:"06_dedup/{sample}_{cb}.dedup.bam", "06_dedup/{sample}_{cb}.dedup.bam.bai"
	output: "09_APA_matrix/bed/{sample}_{cb}.bed"
	shell: "bedtools bamtobed -i {input[0]} > {output}"


# the 2nd of input depend on manually exec steps.
rule addFreq_to_pas:
	input:"09_APA_matrix/bed/{sample}_{cb}.bed", "08_merge_pA/pasPostions_siteAndIncludes_PY_s.json"
	output: "09_APA_matrix/freq/{sample}_{cb}.freq"
	script: "../scripts/a06_addFreq_to_pas.py"


rule getId_list:
	output: "09_APA_matrix/id_list.txt"
	run: 
		fw=open(output[0], 'w')
		for cb in CBS:
			fw.write(SI[0] +"_"+ cb  +  "\n")
		fw.close()


rule get_apa_Matrix:
	input: 
		id="09_APA_matrix/id_list.txt", 
		files=expand("09_APA_matrix/freq/{sample}_{cb}.freq", sample=SI, cb=CBS)
	output: "09_APA_matrix/apa_matrix.df.txt"
	params: dir="09_APA_matrix/freq/"
	log: "09_APA_matrix/apa_matrix.df.txt.log"
	shell: "bash {ScriptPath}/scripts/a06_get_apa_matrix.sh {input.id} {output} {params.dir} >{log} 2>&1"
