# Quantification of Splice Junction Usage

This step discovers and quantifies the usage of all splice junctions in a lrRNA-seq cohort. A large majority of the splicing analysis in this paper utilizes these splice junction usage estimates. See our paper methods for more details about how splice junction usage is quantified. This analysis is required for all downstream analysis.

## Dependencies

**Tools:**

* Python
    * [ncls](https://github.com/pyranges/ncls)
    * [numpy](https://numpy.org/)
    * [pandas](https://pandas.pydata.org/)
    * [pysam](https://pysam.readthedocs.io/en/latest/usage.html#working-with-vcf-bcf-formatted-files)
    * [tqdm](https://github.com/tqdm/tqdm)

## Scripts (included in this folder)

* [get_sample_splice_junctions.py](https://github.com/Xinglab/BDB_paper/blob/main/sj_quant/get_sample_splice_junctions.py)
* [quantify_splice_junctions.py](https://github.com/Xinglab/BDB_paper/blob/main/sj_quant/quantify_splice_junctions.py)
* [quantify_splice_junction_usage.proportions.py](https://github.com/Xinglab/BDB_paper/blob/main/sj_quant/quantify_splice_junction_usage.proportions.py)
* [quantify_splice_junction_usage.counts.py](https://github.com/Xinglab/BDB_paper/blob/main/sj_quant/quantify_splice_junction_usage.counts.py)

## Steps:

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

Then, aggregate all discovered splice junctions into a single cohort-level file. You can do something like

```awk '!seen[$0]++' ***ALL get_sample_splice_junctions.py OUTPUT FILES*** > ***cohort-level splice junctions file***```

**2. Quantify reads relevant to each splice junction across the cohort**

Using the list of splice junctions from the previous step, we now quantify the relevant read types for each splice junction for each individual of our cohort. To do so, run the script ```quantify_splice_junctions.py``` on each individual's lrRNA-seq bam file.

Here is the usage of this python script:
```
usage: quantify_splice_junctions.py [-h] -i /path/to/input/read/alignments/BAM
                                    -p /path/to/population_splice_junctions/tsv -m M -f /path/to/genome/fasta
                                    -o /path/to/output/file

Extracts and quantifies unique splice junctions associated with a set of input genes for a given file of long-read RNA
sequencing read alignments from a single sample

options:
  -h, --help            show this help message and exit
  -i /path/to/input/read/alignments/BAM
                        Path to BAM file of input read alignments from your sample. Make sure your BAM is sorted.
  -p /path/to/population_splice_junctions/tsv
                        Path to file generated from collating the results of get_sample_splice_junctions.py
  -m M                  Minimum MAPQ score for read alignments
  -f /path/to/genome/fasta
                        Path to hg38 fasta (must be indexed)
  -o /path/to/output/file
                        Path to output file. Please ensure this is in the format of {SAMPLE_NAME}.sj.quant. Note that
                        {SAMPLE_NAME} cannot contain a "."
```

**3. Quantify splice junction usage (two options)**

The previous step gives us the data we need to quantify splice junction usage of all splice junctions in our cohort. In our paper, the sjQTL analysis uses splice junction usage proportions, whereas the allele-specific splicing and genetic disease diagnosis analyses operate on the readcount level (see paper methods for more details). Because these two ways of quantifying splice junction usage are different, we provide seperate scripts to calculate them. 

To calculate splice junction usage proportions used in the sjQTL analysis, run the script ```quantify_splice_junction_usage.proportions.py```

Here is the usage of this python script:
```
usage: quantify_splice_junction_usage.proportions.py [-h]
                                                     -d /path/to/directory/with/splice/junction/quantification/files
                                                     -o /path/to/output/tsv [-n N]

Collates the results of splice junction quantification into a splice junction usage matrix and associates each
quantifed splice junction to its gene(s).

options:
  -h, --help            show this help message and exit
  -d /path/to/directory/with/splice/junction/quantification/files
                        Directory containing all quantified splice junction output files for your samples generated by
                        quantify_splice_junctions.py
  -o /path/to/output/tsv
                        Path to output splice junction matrix tsv file
  -n N                  Minimum number of reads required in the denominator of the splice junction usage calculation
                        (Default: 20)
```

To calculate splice junction usage readcounts used in the allele-specific splicing and genetic disease diagnosis analyses, run the script ```quantify_splice_junction_usage.counts.py```

Here is the usage of this python script:
```
usage: quantify_splice_junction_usage.counts.py [-h] -d /path/to/directory/with/splice/junction/quantification/files
                                                -gtf /path/to/GTF/file -o /path/to/output/tsv
                                                -sj_to_gene /path/to/output/tsv

Collates the results of splice junction quantification into a splice junction usage matrix and associates each
quantifed splice junction to its gene(s).

options:
  -h, --help            show this help message and exit
  -d /path/to/directory/with/splice/junction/quantification/files
                        Directory containing all quantified splice junction output files for your samples generated by
                        quantify_splice_junctions.py
  -gtf /path/to/GTF/file
                        Path to the GTF file containing gene to transcript to exon mappings
  -o /path/to/output/tsv
                        Path to output splice junction matrix tsv file
  -sj_to_gene /path/to/output/tsv
                        Path to output splice junction to gene(s) tsv file
```

Note that for some analyses, it may be important to know the genes associated with each splice junction. The ```quantify_splice_junction_usage.counts.py``` script outputs this information. Note that ```quantify_splice_junction_usage.proportions.py``` does not output this information, so if you want it, you need to run ```quantify_splice_junction_usage.counts.py```.