# Code repo for scPolyA-seq2

> scPolyA-seq2 generates a strand-specific, 3′-end RNA-seq library with UMIs.

## scPolyA-pipe2

A pipeline to generate polyA sites and a single-cell polyA site matrix from raw FASTQ data of scPolyA-seq2.



**How to use scPolyA-pipe2 to perform de novo polyA site discovery and generate an APA matrix from scPolyA-seq2 data?**

### 1. Download this pipeline and install the required software.

Download the set of snakemake rules (rules/, scripts/) in scPolyA-pipe2 to anywhere on your Linux system, and install some required software.

```
Our tests are based on the following environments:
OS: CentOS 7
$ python3 -V #Python 3.10.14
$ snakemake --version  #7.32.4
$ R --version  #R version 4.3.3 (2024-02-29) -- "Angel Food Cake"
$ STAR --version #2.7.10b
$ fastqc --version  #FastQC v0.12.1
$ multiqc --version #multiqc, version 1.25.2

$ samtools --version
samtools 1.21
Using htslib 1.21
Copyright (C) 2024 Genome Research Ltd.

$ bedtools bamtobed --version
Tool:    bedtools bamtobed (aka bamToBed)
Version: v2.31.1
```

### 2. Prepare the raw FASTQ files.

Go to your working directory and place your FASTQ file and cell barcode file there.

```
$ cd /data/wangjl/scPolyA-seq2/chenxi/PBMC/0hRep1/

# (1) For plate-based data in our assay, put the R2 FASTQ files in raw/, e.g.:
raw/0hRep1.R1.fastq.gz
raw/0hRep1.R2.fastq.gz

# (2) Put the cell barcode file (or a soft link to it) here:
raw/cell_barcode.txt # one barcode per line; 384 rows in total for this project
```


### 3. Set up the configuration file

Create a new file named config.yaml in the working directory and add the necessary initial settings to it.

```
$ head config.yaml
STAR_INDEX: /data/jinwf/wangjl/ref/hg38/gencode/index/STAR/
GTF: /data/jinwf/wangjl/ref/hg38/gencode/GRCh38.p13.gtf
REF_BED: /data/jinwf/wangjl/ref/hg38/gencode/hg38.Genecode.V39.bed12
#STAR_INDEX: /home/wangjl/data/ref/GRCm39/gencode/index/STAR/
#REF_BED: /home/wangjl/data/ref/GRCm39/gencode/vM28.annotation.sort.bed12
Random_CB: [AACGGGTT, GCCCATCC, AAGAAGGA, TGGAGATG, TAGAGGAG, AATAGGTC, ACGGTGCA, CACGGCCT, TCCCTCCG, CAGCGCTT]
samples:
 - 0hRep1
cellBarcode:
 - AGTAAACC
 - CCGTTTAG
 - GACGCCGA
... # 384 cell barcodes in total, listed in raw-example/cell_barcode.txt
```

Example file: `raw-example/config.yaml-example`


### 4. Run the pipeline

We recommend opening a Tmux session in case the pipeline stops due to a network error.

Run the pipeline from the working directory:

```
$ snakemake -s /data/wangjl/scPolyA-seq2/chenxi/GitHub/scPolyA-pipe2/mainB2.smk  -j 100 -p

Parameters: 
-s absolute path to the Snakemake main script.
-j number of CPU cores to use.
-p print the command used in each rule.

-n (optional) add this flag for a dry run.
```

Wait until the workflow finishes.



# Visualization

Code for generating each figure is organized in directories `Figure1/` through `Figure6/`, and reusable visualization scripts and configuration files are placed under `src/`.


# Naming styles

> Better to use the Seurat style.

> `Functions` are actions and use `CamelCase` for better visibility; `variables` are data and use `snake_case` for improved readability.

- variable name: `exp_data`, `sce_obj`, `pbmc_small`, `cluster_markers`, `deg_results`
- function name: Verb_nouns like `VlnPlot()`, `CreateSeuratObject()`, `FindVariableFeatures()`, `FilterLowQualityCells`
- function parameters: `min.cells = 3`, `min.features = 200`
- get elements in a object: `sce@assays$RNA@counts`, `@` to get a inner object, `$` to get a base data type.
- Constant: Upper Letters with type end like `K_int`
- file names: letter, number, not blank, like `a01_plot_vln.R`
