# v0.2 add --outFilterMatchNminOverLread 0.13 --outFilterScoreMinOverLread 0.13
# 0.3 add GX GN
# 0.4 add --limitBAMsortRAM 41234567890 to curb errors: EXITING because of fatal ERROR: not enough memory for BAM sorting: 
rule STAR_solo:
	input: "raw/cell_barcode.txt", "raw/{sample}.R1.fastq.gz", "raw/{sample}.R2.fastq.gz"
	output:"B01_STAR_solo/{sample}_Aligned.sortedByCoord.out.bam"
	params: outdir="B01_STAR_solo/{sample}_"
	threads: 30
	log:"B01_STAR_solo/{sample}_Aligned.sortedByCoord.out.bam.log"
	shell: "STAR --runThreadN {threads} \
	--genomeDir  {STAR_INDEX} \
	--readFilesIn {input[2]} {input[1]} \
	--soloType CB_UMI_Simple \
	--soloCBstart 1 --soloCBlen 8 \
	--soloUMIstart 9 --soloUMIlen 10 \
	--soloBarcodeReadLength 0 \
	--readFilesCommand zcat \
	--outSAMtype BAM SortedByCoordinate \
	--soloCBwhitelist {input[0]} \
	--limitBAMsortRAM 41234567890 \
	--outSAMattributes CB UB NH HI AS nM GX GN \
	--outFilterMatchNminOverLread 0.13 --outFilterScoreMinOverLread 0.13 \
	--outFileNamePrefix {params.outdir} >{log} 2>&1"
