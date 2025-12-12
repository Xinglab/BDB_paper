# Quantification of Splice Junction Usage

This step discovers and quantifies the usage of all splice junctions in a lrRNA-seq cohort. A large majority of the splicing analysis in this paper utilizes these splice junction usage estimates. See our paper methods for more details about how splice junction usage is quantified. This analysis is required for all downstream analysis.

NOTE: this step may take a lot of computational resources. We recommend that you have access to a compute cluster to perform this step.

## Prerequisites

* You should have already run the [Processing raw nanopore sequencing data](https://github.com/Xinglab/BDB_paper/tree/main/nanopore_data_processing) step and have analysis ready lrRNA-seq bam files.
* You should have already run the [Full-length transcript discovery and quantification with ESPRESSO](https://github.com/Xinglab/BDB_paper/tree/main/espresso) step. Specifically, we need to have the GTF file that was input to the second-pass ESPRESSO run to get the splice junctions used in each transcript isoform and the transcript isoform to gene mappings for all novel and annotated transcripts.
* Have the hg38 genome fasta ready. Some scripts will use it.

## Dependencies

**Tools:**

* [Picard](https://broadinstitute.github.io/picard/)
* Python
    * [ncls](https://github.com/pyranges/ncls)
    * [numpy](https://numpy.org/)
    * [pandas](https://pandas.pydata.org/)
    * [pysam](https://pysam.readthedocs.io/en/latest/usage.html#working-with-vcf-bcf-formatted-files)
    * [tqdm](https://github.com/tqdm/tqdm)

## Scripts (included in this folder)

* [extract_sj_info_from_reads.py](https://github.com/Xinglab/BDB_paper/blob/main/sj_quant/extract_sj_info_from_reads.py)
* [get_sample_splice_junctions.py](https://github.com/Xinglab/BDB_paper/blob/main/sj_quant/get_sample_splice_junctions.py)
* [make_splice_junction_usage_matrix.counts.py](https://github.com/Xinglab/BDB_paper/blob/main/sj_quant/make_splice_junction_usage_matrix.counts.py)
* [make_splice_junction_usage_matrix.proportions.py](https://github.com/Xinglab/BDB_paper/blob/main/sj_quant/make_splice_junction_usage_matrix.proportions.py)
* [quantify_splice_junction_usage.py](https://github.com/Xinglab/BDB_paper/blob/main/sj_quant/quantify_splice_junction_usage.py)

## Steps:

NOTE: many of these scripts require a read MAPQ threshold. Any reads with a MAPQ less than the provided threshold will be ignored. We use a MAPQ threshold of 1 in our paper, but feel free to adjust this as you see fit.

**1. Discover all splice junctions used in the cohort**

First, we discover all splice junctions used in any individual of the cohort. To do this, run the ```get_sample_splice_junctions.py``` script seperately on each sample's lrRNA-seq bam file. 

Here is the usage of this python script:

```
usage: get_sample_splice_junctions.py [-h] -i /path/to/input/read/alignments/BAM -m M -f /path/to/genome/fasta
                                      -o /path/to/output/file

Extracts unique splice junctions for a given file of long-read RNA sequencing read alignments from a single sample

options:
  -h, --help            show this help message and exit
  -i /path/to/input/read/alignments/BAM
                        Path to BAM file of input read alignments from your sample
  -m M                  Minimum MAPQ score for read alignments
  -f /path/to/genome/fasta
                        Path to hg38 fasta (must be indexed)
  -o /path/to/output/file
                        Path to output file.
``` 

Then, aggregate all discovered splice junctions into a single cohort-level file. You can do this by running the bash command:

```awk '!seen[$0]++' ***ALL get_sample_splice_junctions.py OUTPUT FILES*** > ***cohort-level splice junctions file***```

**2. Split lrRNA-seq bams into smaller bams for parallel processing**

To parallelize the processing of data, splice each lrRNA-seq bam into smaller bams each containing a manageable number of reads. To do this, you can use picard and run the following command: 

```java -jar /scr1/users/wud3/repos/picard/picard.jar SplitSamByNumberOfReads --INPUT ***INPUT_BAM*** --OUTPUT ***OUTPUT_DIR*** --OUT_PREFIX ***SAMPLE_NAME_USED_BY_ORIGINAL_BAM*** --SPLIT_TO_N_READS ***N_READS***```

After running this command, ```***OUTPUT_DIR***``` will contain a set of smaller bam files that togeather contain all the reads in ```***INPUT_BAM***```. However, each smaller bam will only have ```***N_READS***``` reads in it. We used 2,000,000 as our input for the ```--SPLIT_TO_N_READS``` argument, but feel free to adjust it based on your circumstances.

For example, if you are splitting the file ```sample1.bam```, ```***OUTPUT_DIR***``` will contain bam files named: ```sample1_01.bam```, ```sample1_02.bam```, ```sample1_03.bam```, and so on. 

Make sure the ```***SAMPLE_NAME_USED_BY_ORIGINAL_BAM***``` prefix given as an argument to ```--OUT_PREFIX``` is the same as that used in the original ```***INPUT_BAM***``` file. Lastly, make sure that all output files produced by this script are indexed with ```samtools index```

**3. Quantify reads relevant to each splice junction across BAMs**

Using the list of splice junctions and the split bams from the previous steps, extract splice junction usage information for each read in each bam file. To do so, run the script ```extract_sj_info_from_reads.py``` on each bam file generated by the previous step.

Here is the usage of this python script:
```
usage: extract_sj_info_from_reads.py [-h]
                                     -i /path/to/input/read/alignments/BAM
                                     -p /path/to/population_splice_junctions/tsv
                                     -m M -f /path/to/genome/fasta
                                     -o /path/to/output/file

Extracts splice junction usage information associated with each read for a
given file of long-read RNA sequencing read alignments from a single sample

options:
  -h, --help            show this help message and exit
  -i /path/to/input/read/alignments/BAM
                        Path to BAM file of input read alignments from your
                        sample. Make sure your BAM is sorted and indexed.
  -p /path/to/population_splice_junctions/tsv
                        Path to output file generated from
                        get_population_splice_junctions.py
  -m M                  Minimum MAPQ score for read alignments
  -f /path/to/genome/fasta
                        Path to hg38 fasta (must be indexed)
  -o /path/to/output/file
                        Path to output file. Please ensure this is in the
                        format of {SAMPLE_NAME}.sj.quant.
```

Make sure to keep the naming convention of your input bam files. Specifically, if the split input bam is named ```sample1_01.bam```, name the output file ```sample1_01.sj.quant```

This script will produce a read-to-splice junction quantification file for the input bam. 

**4. Quantify splice junction usage counts**

Using the extracted splice junction information for each read for each bam file from the previous step, we can now quantify the usage of each splice junction in that bam file with the ```quantify_splice_junction_usage.py``` script. Run ```quantify_splice_junction_usage.py``` on each output file generated by the previous step.

Here is the usage of this python script:

```
usage: quantify_splice_junction_usage.py [-h]
                                         -i /path/to/splice/junction/quantification/file/to/process
                                         -p /path/to/population_splice_junctions/tsv
                                         -o /path/to/output/tsv

Collates the results of splice junction quantification into a splice junction
usage matrix and associates each quantifed splice junction to its gene(s).

options:
  -h, --help            show this help message and exit
  -i /path/to/splice/junction/quantification/file/to/process
                        Input splice junction quantification file
  -p /path/to/population_splice_junctions/tsv
                        Path to file generated from collating the results of
                        get_sample_splice_junctions.py
  -o /path/to/output/tsv
                        Path to output splice junction quantification tsv
                        file
```

Note that while the same splice junction may be quantified in two bam files that come from the same sample, the next step will handle collating those quantifications into a single, sample-level quantification of splice junction usage.

Importantly, aggregate the output files of this step into one directory and make sure this directory does not contain anything else. This will used in the next step.

**5. Make splice junction usage matrices (two options)**

The previous step gives the data needed to quantify splice junction usage of all splice junctions in across the cohort. In our paper, the sjQTL analysis uses splice junction usage proportions, whereas the allele-specific splicing and genetic disease diagnosis analyses operate on the readcount level (see paper methods for more details). Because these two ways of quantifying splice junction usage are different, seperate scripts are provided to calculate them. 

To calculate splice junction usage proportions used in the sjQTL analysis, run the script ```make_splice_junction_usage_matrix.proportions.py``` using the output files generated by the previous step.

Here is the usage of this python script:

```
usage: make_splice_junction_usage_matrix.proportions.py [-h] -d /path/to/directory/with/splice/junction/quantification/files -o /path/to/output/tsv [-n N]

Collates the results of splice junction quantification into a splice junction usage matrix and associates each quantifed splice junction to its gene(s).

options:
  -h, --help            show this help message and exit
  -d /path/to/directory/with/splice/junction/quantification/files
                        Directory containing all quantified splice junction output files for your samples generated by quantify_splice_junction_usage.py
  -o /path/to/output/tsv
                        Path to output splice junction matrix tsv file
  -n N                  Minimum number of reads required in the denominator of the splice junction usage calculation (Default: 20)

```

To calculate splice junction usage readcounts used in the allele-specific splicing and genetic disease diagnosis analyses, run the script ```make_splice_junction_usage_matrix.counts.py``` using the output files generated by the previous step. In order to associate splice junctions to genes, this script also needs the GTF file produced by step 4 of the [espresso](https://github.com/Xinglab/BDB_paper/tree/main/espresso) analysis (ie the output of the script ```processSQANTI3.R```).

Here is the usage of this python script:

```
usage: make_splice_junction_usage_matrix.counts.py [-h] -d /path/to/directory/with/splice/junction/quantification/files -gtf /path/to/GTF/file -o /path/to/output/tsv
                                                   -sj_to_gene /path/to/output/tsv

Collates the results of splice junction quantification into a splice junction usage matrix and associates each quantifed splice junction to its gene(s).

options:
  -h, --help            show this help message and exit
  -d /path/to/directory/with/splice/junction/quantification/files
                        Directory containing all quantified splice junction output files for your samples generated by quantify_splice_junction_usage.py
  -gtf /path/to/GTF/file
                        Path to the GTF file containing gene to transcript to exon mappings
  -o /path/to/output/tsv
                        Path to output splice junction matrix tsv file
  -sj_to_gene /path/to/output/tsv
                        Path to output splice junction to gene(s) tsv file
```

Note that for some analyses, it may be important to know the genes associated with each splice junction. The ```make_splice_junction_usage_matrix.counts.py``` script outputs this information. Note that ```make_splice_junction_usage_matrix.proportions.py``` does not output this information, so if you want it, you need to run ```make_splice_junction_usage_matrix.counts.py```.
