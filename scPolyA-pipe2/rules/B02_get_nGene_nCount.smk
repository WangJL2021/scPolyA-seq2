rule get_nGene_nCount:
	input: "B01_STAR_solo/{sample}_Aligned.sortedByCoord.out.bam" #"B01_STAR_solo/{sample}_Solo.out/Gene/raw/matrix.mtx"
	output: "B01_STAR_solo/{sample}.nGene.nCount.df.txt"
	params: infile="B01_STAR_solo/{sample}_Solo.out/Gene/raw/"
	shell: "Rscript {ScriptPath}/scripts/get_nGene_nCount.R {params.infile} {output}"
