configfile: "config.yaml"
SI=config["samples"]
CBS=config["cellBarcode"]
#STAR_INDEX = config["STAR_INDEX"]

#ScriptPath="/data/jinwf/wangjl/chenxi/pipeline/"
ScriptPath="/data/wangjl/scPolyA-seq2/chenxi/pipeline/"

debug=False

print("#################################################")
print(f"~~~~~~~~~~~~~~~Debug Mode: {debug}~~~~~~~~~~~~~~~")
print("~~~~~~~~~~~~~~scPolyA-seq2 pipeline~~~~~~~~~~~~~~")
print("~~~~~~~~~~~~~~~~By Junliang Wang~~~~~~~~~~~~~~~~~")
print("~~~~~~~~~~~~~~~~~~~~2023.05.7~~~~~~~~~~~~~~~~~~~~")
print("#################################################")


# from bam by Star Solo or 10x cell ranger;
#$ snakemake -s /data/wangjl/scPolyA-seq2/chenxi/pipeline/mainB2.smk  -j 100 -pn
# or
#$ snakemake -s /home/wangjl/data/scPolyA-seq2/chenxi/pipeline/mainB2.smk  -j 100 -pn

# v0.2 step 2 add -F 2820
# v0.3 add include in step1;

# v0.3-1 re-write again: each step in one dir
rule all:
    input: 
        expand("B02_small_bam/{cb}.bam", cb=CBS),
        expand("B03_bam_rmdup/{cb}.bam", cb=CBS),
        expand("B04_bam_pA/pA_{cb}.bam", cb=CBS),
        "B05_pA_pct/pA_ratio.stat.txt",


# step1: mapping with star solo Or cell ranger
# f"B01_STAR_solo/{SI[0]}_Aligned.sortedByCoord.out.bam"
include: "rules/B01_STAR_solo.smk"



# step2: split bam by CB and mapQ>=255 & -F 2820
# use two-step to reduce time.
rule bam_index:
    input: "{sample}.bam"
    output:"{sample}.bam.bai"
    threads: 2
    shell: "samtools index -@ {threads} {input}"

rule filter_bam:
    # input: "B01_STAR_solo/{sample}_Aligned.sortedByCoord.out.bam".format( sample=SI[0])
    input:  f"B01_STAR_solo/{SI[0]}_Aligned.sortedByCoord.out.bam"
    output: f"B02_small_bam/{SI[0]}_Aligned.sortedByCoord.out.filtered.bam"
    log:    f"B02_small_bam/{SI[0]}_Aligned.sortedByCoord.out.filtered.bam.log"
    threads: 20
    params: subset="chr10" if debug==True else ""
    #delete the chr10 when in product mode!
    shell: "samtools view -@ {threads} -q 255 -F 2820 \
        -o {output} {input} {params.subset} \
        && samtools index -@ {threads} {output} >{log} 2>&1"

rule split_filter_samtools:
    input: f"B02_small_bam/{SI[0]}_Aligned.sortedByCoord.out.filtered.bam"
    output: "B02_small_bam/{cb}.bam"
    log: "B02_small_bam/log/{cb}.bam.log"
    threads: 2
    shell: "samtools view -@ {threads} -D CB:01_fq_cb/cbs/{wildcards.cb}.txt \
        -o {output} {input} && samtools index {output} >{log} 2>&1"



# step3: rm dup with umi_tools dedup
rule rmdup_bam_umi_tools:
    input: "B02_small_bam/{cb}.bam", "B02_small_bam/{cb}.bam.bai"
    output: 
        "B03_bam_rmdup/{cb}.bam",
        "B03_bam_rmdup/tsv/{cb}_per_umi_per_position.tsv"
    params: stats="B03_bam_rmdup/tsv/{cb}"
    log: "B03_bam_rmdup/log/{cb}.bam.log"
    shell: "umi_tools dedup -I {input[0]} \
        --output-stats={params.stats} \
        -S {output[0]} \
        --extract-umi-method=tag --umi-tag=UB  --cell-tag=CB \
        --per-cell \
        --method directional >{log} 2>&1"



# step4: split pA & nonpA bam
rule split_bam_by_pA:
    input: "B03_bam_rmdup/{cb}.bam", "B03_bam_rmdup/{cb}.bam.bai"
    output: 
        "B04_bam_pA/pA_{cb}.bam", 
        "B04_bam_pA/nonpA_{cb}.bam" 
    log: "B04_bam_pA/log/{cb}.log"
    params: ScriptPath=ScriptPath
    shell: "python3 {params.ScriptPath}/scripts/split_bam_by_pA.py -I {input[0]} -O {output[0]} \
        -O2 {output[1]} >{log} 2>&1"



# step5: pool pA pct
#$ id="TCCAGAGACTTCCG-1" && echo $id `tail -n 1 B04_bam_pA/log/${id}.log` | sed 's/,//g' | sed -e 's/total://' -e 's/pA_reads://' -e 's/pA_pct://'
#TCCAGAGACTTCCG-1 7904 353 4.47
rule get_each_pA_pct:
    input: "B04_bam_pA/pA_{cb}.bam", "B04_bam_pA/pA_{cb}.bam.bai"
    output: temp("B05_pA_pct/stat_{cb}_pA_ratio.df.txt")
    params: id="{cb}", logfile="B04_bam_pA/log/{cb}.log"
    shell: "echo {params.id} `tail -n 1 {params.logfile}` | sed 's/,//g' | \
        sed -e 's/total://' -e 's/pA_reads://' -e 's/pA_pct://' >> {output}"

rule merge_pA_pct:
    input: expand("B05_pA_pct/stat_{cb}_pA_ratio.df.txt", cb=CBS)
    output: "B05_pA_pct/pA_ratio.stat.txt"
    shell: "cat {input} > {output}"

