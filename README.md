# Birth Defects Biorepository Paper Code

This repository contains the code to reproduce the results from the Birth Defects Biorespository (BDB) paper. Each subfolder of this repository represents a major analysis that was performed and will contain its own README.md with instructions on how to run the analysis along with the necessary code. 

## Abbreviations used

lrRNA-seq = long-read RNA-sequencing

## Analyses not present in this repository

We assume that VCF files for cohort-level DNA sequencing data is present. There are numerous established pipelines for variant calling on DNA sequencing data. One example includes the GATK HaplotypeCaller pipeline (https://gatk.broadinstitute.org/hc/en-us/articles/360035535932-Germline-short-variant-discovery-SNPs-Indels), which we used to get our DNA variant calls.

## Table of Contents for Major Analyses

### 1. Processing raw nanopore sequencing data

This analysis processes raw nanopore sequencing data into bam files. This analysis is required for all downstream analyses.

Please refer to the [nanopore_data_processing] (https://github.com/Xinglab/BDB_paper/tree/main/nanopore_data_processing) folder for full details. 

[This is an external link to genome.gov](https://www.genome.gov/)

### 2. DNA to RNA sample consistency validation

This analysis checks the agreement between variants called from lrRNA-seq and genome sequencing. 

Please refer to the "espresso" folder for full details.

### 3. Full-length transcript discovery and quantification with ESPRESSO

This analysis discovers and quantifies full-length transcript isoforms using our lab's ESPRESSO tool. This analysis is required for all downstream analysis.

Please refer to the "espresso" folder for full details.

### Issues

For questions and concerns feel free to open an issue in this repository. We will get back to you as soon as possible. 
