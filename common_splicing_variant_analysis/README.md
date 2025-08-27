# Common splicing variant discovery and analysis (sjQTL analysis)

This analysis discovers common splicing variants and characterizes their molecular and phenotypic effects. Specifically, this analysis includes splice junction QTL (sjQTL) mapping, sjQTL fine-mapping, sjQTL event classification, GWAS colocalization, CDK2AP, TLR1, and CDK10 splicing event QTL analyses highlighted in the paper, and GTEx sQTL overlap analysis.

Because this section comprises many different analyses, each one will have its own dedicated section with steps.

## Table of contents for major analyses

### 1. sjQTL mapping
### 2. GTEx sQTL overlap analysis

## 1. sjQTL mapping

### Dependencies

**Tools:**

* [bcftools](https://samtools.github.io/bcftools/)
* [plink2](https://www.cog-genomics.org/plink/2.0/)
* Python
    * [cyvcf2](https://brentp.github.io/cyvcf2/)
    * [ncls](https://github.com/pyranges/ncls)
    * [numpy](https://numpy.org/)
    * [pandas](https://pandas.pydata.org/)
    * [statsmodels](https://www.statsmodels.org/stable/index.html)
    * [tqdm](https://github.com/tqdm/tqdm)

### Scripts (included in this folder)

* [get_variant_matrix_QTL.py](https://github.com/Xinglab/BDB_paper/blob/main/common_splicing_variant_analysis/get_variant_matrix_QTL.py)
* [sjQTL_prep.py](https://github.com/Xinglab/BDB_paper/blob/main/common_splicing_variant_analysis/sjQTL_prep.py)
* [sjQTL.py](https://github.com/Xinglab/BDB_paper/blob/main/common_splicing_variant_analysis/sjQTL.py)
* [collate_QTL_results.py](https://github.com/Xinglab/BDB_paper/blob/main/common_splicing_variant_analysis/collate_QTL_results.py)
* [select_significant_sjQTL_results.py](https://github.com/Xinglab/BDB_paper/blob/main/common_splicing_variant_analysis/select_significant_sjQTL_results.py)

### Steps:

**1. Get variant dosage matrix**

Run ```get_variant_matrix_QTL.py``` on your genome sequencing VCFs to get the matrix of variants and their dosages in the cohort.

Here is the usage of this python script:
```
usage: get_variant_matrix_QTL.py [-h] -v /path/to/input/VCF/file -o /path/to/output/file

Generates a tsv file with rows as variants and columns as samples, which each entry specifying the number of copies of the corresponding sample has for that corresponding variant.

options:
  -h, --help            show this help message and exit
  -v /path/to/input/VCF/file
                        Input VCF file containing all variants for all samples in your QTL population
  -o /path/to/output/file
                        Path to the output tsv file
```

**2. Calculating genotype principal components (PCs)**

To control for population stratification, we include the top 10 genotype PCs in our sjQTL regressions. 

NOTE: A file that we refer to as ```***SEX_FILE***``` is needed for some of the steps in this section. This file is a tsv file with sex information of individuals in the cohort. This file needs to have three columns. The first column contain "0" for all individuals of the cohort. The second column must contain the sample id for all individuals in the cohort as it appears in the VCF file. Lastly, the third column must contain the sex ("1" for male, "2" for female) for its corresponding sample (the sample id in the second column). This is not necessarily used to calculate the PCs, but is necessary to run the plink2 command without issues. 

Calculate these PCs with the following steps:

&nbsp; &nbsp; &nbsp; &nbsp; **A. Subset to variants that have a minor allele count (MAC) of 5 or more**

&nbsp; &nbsp; &nbsp; &nbsp; Run:

&nbsp; &nbsp; &nbsp; &nbsp; ```bcftools norm -m -any ***COHORT VCF FILE*** | bcftools view -c 5:minor -Oz -o ***COHORT MAC FILTERED OUTPUT VCF FILE***``` 

&nbsp; &nbsp; &nbsp; &nbsp; **B. Subset to variants that have a minor allele frequency (MAF) of 0.05 or more**

&nbsp; &nbsp; &nbsp; &nbsp; Run:

&nbsp; &nbsp; &nbsp; &nbsp; ```plink2 --vcf ***VCF FILE FROM PREVIOUS STEP*** --update-sex ***SEX_FILE*** 'col-num=3' --split-par hg38 --set-all-var-ids @:#[hg38]\$r,\$a --new-id-max-allele-len 500 --maf 0.05 --export vcf --out ***COHORT MAF FILTERED OUTPUT VCF FILE***```

&nbsp; &nbsp; &nbsp; &nbsp; **C. Linkage disequilibrium (LD) pruning**

&nbsp; &nbsp; &nbsp; &nbsp; Run:

&nbsp; &nbsp; &nbsp; &nbsp; ```plink2 --vcf ***VCF FILE FROM PREVIOUS STEP*** --update-sex ***SEX_FILE*** 'col-num=3' --split-par hg38 --indep-pairwise 50 10 0.1 --out ***LD PRUNED OUTPUT VARIANTS FILE***```

&nbsp; &nbsp; &nbsp; &nbsp; to select a list of variants that are in rough linkage equilibrium with one another. This command will output two files, one that ends in ```*.prune.in``` and one that ends in ```*.prune.out```. The file containing our desired variants is the file that ends in ```*.prune.in```. To select those variants run:

&nbsp; &nbsp; &nbsp; &nbsp; ```plink2 --vcf ***VCF FILE FROM PREVIOUS STEP*** --update-sex ***SEX_FILE*** 'col-num=3' --split-par hg38 --extract *** *.prune.in file*** --export vcf bgz --out ***LD PRUNED OUTPUT VCF FILE***```

&nbsp; &nbsp; &nbsp; &nbsp; **D. Run PCA on the LD pruned vcf file**

&nbsp; &nbsp; &nbsp; &nbsp; Finally, run 

&nbsp; &nbsp; &nbsp; &nbsp; ```plink2 --vcf ***VCF FILE FROM PREVIOUS STEP*** --update-sex ***SEX_FILE*** 'col-num=3' --split-par hg38 --pca 10 --out ***PCs OUTPUT FILE***```

&nbsp; &nbsp; &nbsp; &nbsp; to calculate the first 10 PCs for the LD-pruned vcf file. These PCs will be used as covariates in the sjQTL analysis.

**3. sjQTL mapping**

To perform sjQTL mapping, run the following scripts:

&nbsp; &nbsp; &nbsp; &nbsp; **A. Generate all (splice junction, variant) pairs to run sjQTL association testing**

&nbsp; &nbsp; &nbsp; &nbsp; Run ```sjQTL_prep.py```

&nbsp; &nbsp; &nbsp; &nbsp; Here is the usage of this python script:

  ```
  usage: sjQTL_prep.py [-h] -s /path/to/splice/junction/usage/file -m /path/to/mutations/file -o /path/to/output/file [--mutation_window MUTATION_WINDOW]

  Generates a file mapping splice junctions to all variants within a specified window of the splice junction. These pairs will be tested in the sjQTL analysis.

  options:
    -h, --help            show this help message and exit
    -s /path/to/splice/junction/usage/file
                          Path to the file generated by quantify_splice_junction_usage.py
    -m /path/to/mutations/file
                          Path to file generated by get_variant_matrix_QTL.py
    -o /path/to/output/file
                          Path to the output tsv file
    --mutation_window MUTATION_WINDOW
                          Window around each end of the splice junction to use when scanning for potential sjQTL variants (default: 200000)

  ```

&nbsp; &nbsp; &nbsp; &nbsp; If you have access to a compute cluster, it will be faster to split the output of sjQTL_prep.py into multiple smaller files and run sjQTL analysis on each subfile simultaneously. You can split the output of sjQTL_prep.py with something like

  ```split -l ***PAIRS_PER_SUBFILE*** -d --additional-suffix=.txt ***sjQTL_prep.py output file*** chunk_```

&nbsp; &nbsp; &nbsp; &nbsp; This command will split the output of sjQTL_prep.py into files with ```***PAIRS_PER_SUBFILE***``` (splice junction, variant) pairs. Each subfile will be named chunk_**.txt and will be compatible with the next step.

&nbsp; &nbsp; &nbsp; &nbsp; **B. Run sjQTL mapping**

&nbsp; &nbsp; &nbsp; &nbsp; Next, run sjQTL mapping with ```sjQTL.py```. Use the output of the last step as the argument to the ```-c``` option. Note that you will also need a .ped file containing the sex of each individual in your population. Here is the format of a ped file (it is tab delimited):

  ```
  family_id	individual_id	paternal_id	maternal_id	sex	phenotype
  BDB199	1017332 976808	976660	1	2
  BDB252	1017337 976892	976818	1	2
  BDB405	1017343 1126924	1017434	2	2
  BDB392	1017344 1040447	1017364	2	2
  BDB141	1017349 1017391	1017520	1	2
  ```
  
&nbsp; &nbsp; &nbsp; &nbsp; Note that the only relevant fields for sjQTL mapping purposes are individual_id and sex. Everything else can be filled with dummy data for ```sjQTL.py```.

&nbsp; &nbsp; &nbsp; &nbsp; Here is the usage of this python script:

  ```
  usage: sjQTL.py [-h] -s /path/to/splice/junction/usage/file -m /path/to/mutations/file -pcs /path/to/plink2/pca/file -ped /path/to/ped/file -c /path/to/chunk/file -o /path/to/output/file [--min_minor_allele_frequency MIN_MAF] [--min_group_size MIN_GROUP_SIZE] [--min_mean_usage MIN_MEAN_USAGE] [--max_mean_usage MAX_MEAN_USAGE] [--usage_range_threshold USAGE_RANGE_THRESHOLD] [--threads N_THREADS]

  Runs sjQTL analysis on a chunk of the (variant, splice junction) pairs generated from sjQTL_prep.py

  options:
    -h, --help            show this help message and exit
    -s /path/to/splice/junction/usage/file
                          Path to the file generated by quantify_splice_junction_usage.py
    -m /path/to/mutations/file
                          Path to file generated by get_variant_matrix_QTL.py
    -pcs /path/to/plink2/pca/file
                          File with top genetic PCs generated by plink2 to use a covariates
    -ped /path/to/ped/file
                          PED file with sex of individuals to use as a covariate
    -c /path/to/chunk/file
                          Chunk file containing (variant, splice junction) pairs to process
    -o /path/to/output/file
                          Path to the output file
    --min_minor_allele_frequency MIN_MAF
                          Minimum minor allele frequency to use for sjQTL testing (default: 0.05)
    --min_group_size MIN_GROUP_SIZE
                          Minimum number of samples (apart from 0) in the 0/0, 0/1, and 1/1 groups for a variant (default: 2)
    --min_mean_usage MIN_MEAN_USAGE
                          Minimum mean splice junction usage (default: 0.05)
    --max_mean_usage MAX_MEAN_USAGE
                          Maximum mean splice junction usage (default: 0.95)
    --usage_range_threshold USAGE_RANGE_THRESHOLD
                          Minimum range of splice junction usage (default: 0.05)
    --threads N_THREADS   Number of cores to use (default: 4)
  ```

&nbsp; &nbsp; &nbsp; &nbsp; **C. FDR correct and collate results**
  
&nbsp; &nbsp; &nbsp; &nbsp; Run ```collate_QTL_results.py``` to collate all sjQTL results into a single file (if you split the sjQTL mapping into many parallel computational runs) and to apply FDR correction. 

&nbsp; &nbsp; &nbsp; &nbsp; Here is the usage of this python script:

  ```
  usage: collate_QTL_results.py [-h] --QTL_results_dir /path/to/QTL/results/dir -o /path/to/output/file

  Collates the results of multiple batch QTL results togeather

  options:
    -h, --help            show this help message and exit
    --QTL_results_dir /path/to/QTL/results/dir
                        Path to the directory containing all QTL results
    -o /path/to/output/file
                        File to write final results to
  ```

&nbsp; &nbsp; &nbsp; &nbsp; **D. Select significant sjQTLs**

&nbsp; &nbsp; &nbsp; &nbsp; Run ```select_significant_sjQTL_results.py``` to select signficant sjQTLs.

&nbsp; &nbsp; &nbsp; &nbsp; Here is the usage of this python script:

  ```
  usage: select_significant_sjQTL_results.py [-h] -i /path/to/sjQTL/full/results/tsv [-FDR FDR_THRESHOLD] [-effect_size Effect Size Threshold] -o /path/to/sjQTL/signficiant/results/tsv

  This script filters the sjQTL results to those that we consider significant. Significance is defined to be those results that have an FDR below a user defined threshold (default: 0.05) and also have an effect size that is above a user defined threshold (default: 0.05).

  options:
    -h, --help            show this help message and exit
    -i /path/to/sjQTL/full/results/tsv
                          Path to the tsv file output of collate_QTL_results.py (the full sjQTL results tsv)
    -FDR FDR_THRESHOLD    FDR threshold to consider an association significant (default: 0.05)
    -effect_size Effect Size Threshold
                          Minimum absolute effect size of a variant to consider association significant (default: 0.05)
    -o /path/to/sjQTL/signficiant/results/tsv
                          Path to output tsv that will contain only signficiant sjQTL associations
  ```

## 2. GTEx sQTL overlap analysis

### Dependencies

**Tools:**

* Python
    * [pandas](https://pandas.pydata.org/)
    * [pyarrow](https://arrow.apache.org/docs/python/index.html)
    * [tqdm](https://github.com/tqdm/tqdm)

### Scripts (included in this folder)

* [get_all_tested_sqtls_gtex_per_tissue.py](https://github.com/Xinglab/BDB_paper/blob/main/common_splicing_variant_analysis/get_all_tested_sqtls_gtex_per_tissue.py)
* [get_gtex_sQTL_overlap.py](https://github.com/Xinglab/BDB_paper/blob/main/common_splicing_variant_analysis/get_gtex_sQTL_overlap.py)

### Databases

* GTEx significant sQTLs (across tissues)
    * Download them [here](https://storage.googleapis.com/adult-gtex/bulk-qtl/v10/single-tissue-cis-qtl/GTEx_Analysis_v10_sQTL.tar)
* GTEx all tested sQTLs (across tissues)
    * Download them [here](https://console.cloud.google.com/storage/browser/gtex-resources/GTEx_Analysis_v10_QTLs/GTEx_Analysis_v10_sQTL_all_associations?pageState=(%22StorageObjectListTable%22:(%22f%22:%22%255B%255D%22))&invt=Abt4kg) 

### Steps:

**1. Get all tested sQTL associations per tissue**

First, we must get all GTEx variants tested for their potential to be sQTLs. After downloading all tested GTEx sQTLs, you will see that there is one parquet file per tissue containing all tested sQTLs for that tissue. On each of these files, run the script ```get_all_tested_sqtls_gtex_per_tissue.py``` to extract a list of all variants tested for their potential to be an sQTL in that tissue.

Here is the usage of this python script:

```
usage: get_all_tested_sqtls_gtex_per_tissue.py [-h] -i /path/to/GTEx/parquet/file -o /path/to/output/file

Extract all (gene, variant) pairs tested for a given GTEx parquet file

options:
  -h, --help            show this help message and exit
  -i /path/to/GTEx/parquet/file
                        Path to parquet file containing tissue sQTL association information from GTEx
  -o /path/to/output/file
                        Path to the output file
```

**2. Perform GTEx sQTL overlap analysis**

With the output of the previous step and all signficiant GTEx sQTLs, run the script ```get_gtex_sQTL_overlap.py``` to see the overlap between sjQTLs discovered using lrRNA-seq data and GTEx sQTLs.

Here is the usage of this python script:

```
usage: get_gtex_sQTL_overlap.py [-h] -all_sjQTLs /path/to/all/sjQTLs/data
                                -sig_sjQTLs /path/to/significant/sjQTLs/data -gtex_data_dir /path/to/GTEx/dir
                                -sj_to_genes_file /path/to/sj/to/genes/file

Find overlap and nonoverlap between long-read sjQTLs and GTEx sQTLs

options:
  -h, --help            show this help message and exit
  -all_sjQTLs /path/to/all/sjQTLs/data
                        Path to the output of collate_QTL_results.py representing all tested sjQTLs
  -sig_sjQTLs /path/to/significant/sjQTLs/data
                        Path to the output of select_significant_sjQTL_results.py representing signficiant sjQTLs
  -gtex_data_dir /path/to/GTEx/dir
                        Path to directory containing significant GTEx sQTL assocation parquet files and files
                        generated from get_all_tested_sqtls_gtex_per_tissue.py
  -sj_to_genes_file /path/to/sj/to/genes/file
                        Path to the splice junction to gene file mapping produced by
                        quantify_splice_junction_usage.counts.py
```

This script will print sjQTL and GTEx sQTL overlap information per tissue and across all tissues. 
