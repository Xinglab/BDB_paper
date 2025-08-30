# sjQTL event classification

This analysis determines the splicing change associated with each sjQTL signal. See paper methods for how this classification actually works.

## Prerequisites

* You should have run the [Full-length transcript discovery and quantification with ESPRESSO](https://github.com/Xinglab/BDB_paper/tree/main/espresso) analysis and have ESPRESSO quantifications and GTF file
* You should have run the [sjQTL mapping](https://github.com/Xinglab/BDB_paper/blob/main/common_splicing_variant_analysis/sjqtl_mapping) analysis and have sjQTL results from that analysis
* You should have run the [sjQTL fine-mapping with SuSiE](https://github.com/Xinglab/BDB_paper/blob/main/common_splicing_variant_analysis/fine_mapping) analysis and have SuSiE fine-mapped sjQTL results

## Dependencies

**Tools:**

* Python
    * [networkx](https://networkx.org/)
    * [numpy](https://numpy.org/)
    * [pandas](https://pandas.pydata.org/)
    * [statsmodels](https://www.statsmodels.org/stable/index.html)
    * [tqdm](https://github.com/tqdm/tqdm)

## Scripts (included in this folder)

* [get_independent_signals.py](https://github.com/Xinglab/BDB_paper/blob/main/common_splicing_variant_analysis/sjqtl_event_classification/get_independent_signals.py)
* [sjqtl_as_classification_prep.py](https://github.com/Xinglab/BDB_paper/blob/main/common_splicing_variant_analysis/sjqtl_event_classification/sjqtl_as_classification_prep.py)
* [get_sjqtl_as_classification.py](https://github.com/Xinglab/BDB_paper/blob/main/common_splicing_variant_analysis/sjqtl_event_classification/get_sjqtl_as_classification.py)

## Steps:

**1. Get a set of independent sjQTL signals**

To avoid redundant computation, we first get set of independent sjQTL signals by taking one variant from each SuSiE credible set. We will classify the splicing event change associated with each of these independent signals. This is accomplished by running ```get_independent_signals.py```. Note that the directory containing SuSiE fine-mapping results from the [sjQTL fine-mapping with SuSiE](https://github.com/Xinglab/BDB_paper/blob/main/common_splicing_variant_analysis/fine_mapping) analysis should be supplied to the ```-i``` option. Additionally, the file of significant sjQTLs produced by step last step of the [sjQTL mapping](https://github.com/Xinglab/BDB_paper/blob/main/common_splicing_variant_analysis/sjqtl_mapping) analysis should be supplied to the ```-sjQTL_results``` option. The output file created by this script will contain independent (splice junction, variant) signals for downstream processing.

Here is the usage of this python script:
```
usage: get_independent_signals.py [-h] -i /path/to/SUSIE/output/files/dir
                                  -sjQTL_results /path/to/significant/sjQTL/results -o /path/to/output/file

Get a list of independent signals from SuSiE results

options:
  -h, --help            show this help message and exit
  -i /path/to/SUSIE/output/files/dir
                        Path to the directory containing all SuSiE output files
  -sjQTL_results /path/to/significant/sjQTL/results
                        Path to the output of select_significant_sjQTL_results.py
  -o /path/to/output/file
                        Output file to write list of variants representing independent signals to
```

**2. Generate set of variant to sj to gene mappings to test**

For each independent sjQTL signal and splice junction, we need to get all genes associated with that splice junction. This will allow us to, on a per splice junction and gene basis, determine the splicing change induced by that sjQTL. To perform this step, run ```sjqtl_as_classification_prep.py```. The output file from the previous step should be supplied to the ```-i``` option. Additionally, the file of significant sjQTLs produced by step last step of the [sjQTL mapping](https://github.com/Xinglab/BDB_paper/blob/main/common_splicing_variant_analysis/sjqtl_mapping) analysis should be supplied to the ```-signficiant_sjQTLs``` option. The transcript isoform quantification file and transcript isoform GTF file produced in the [Full-length transcript discovery and quantification with ESPRESSO](https://github.com/Xinglab/BDB_paper/tree/main/espresso) analysis should be supplied to options ```-isoform_quant_file``` and ```-gtf```, respectively. The output file will contain (variant, sj, gene) triples to test for the splicing event type that the variant induces.

Here is the usage of this python script:
```
usage: sjqtl_as_classification_prep.py [-h] -i /path/to/independent/signals/file
                                       -signficiant_sjQTLs /path/to/significant/sjQTL/results/file
                                       -isoform_quant_file /path/to/ESPRESSO/isoform/quantification/file
                                       -gtf /path/to/ESPRESSO/GTF/file -o /path/to/output/file

Get a list of (variant, sj, gene) triples to test for the splicing event type that the variant induces. The output of
this will be used to run the actual splicing event type analysis.

options:
  -h, --help            show this help message and exit
  -i /path/to/independent/signals/file
                        Path to the file representing independent sjQTL signals generated by
                        get_independent_signals.py
  -signficiant_sjQTLs /path/to/significant/sjQTL/results/file
                        Path to the output of select_significant_sjQTL_results.py
  -isoform_quant_file /path/to/ESPRESSO/isoform/quantification/file
                        Path to the isoform quantification file generated by ESPRESSO
  -gtf /path/to/ESPRESSO/GTF/file
                        Path to the GTF file generated by ESPRESSO
  -o /path/to/output/file
                        Path to the file to write the triplets to
```

**3. Get the splicing event classifications**

Finally, find the splicing event classifications for each independent (variant, splice junction, gene) triplet generated by the previous step. To do this, run ```get_sjqtl_as_classification.py```. The transcript isoform quantification file and transcript isoform GTF file produced in the [Full-length transcript discovery and quantification with ESPRESSO](https://github.com/Xinglab/BDB_paper/tree/main/espresso) analysis should be supplied to options ```-isoform_quant_file``` and ```-gtf```, respectively. Note that you will use the same sample variant dosage and covariate files (ped and genotype PCs) as the regular sjQTL analysis (see [sjQTL mapping](https://github.com/Xinglab/BDB_paper/blob/main/common_splicing_variant_analysis/sjqtl_mapping) page for full details). This is because a similiar QTL-like analysis is used to determine the splicing change induced by a sjQTL signal. 

Here is the usage of this python script:
```
usage: get_sjqtl_as_classification.py [-h] -i /path/to/input/variant/sj/gene/triples/file
                                      -isoform_quant_file /path/to/ESPRESSO/isoform/quantification/file
                                      -gtf /path/to/ESPRESSO/GTF/file -m /path/to/mutations/file
                                      -pcs /path/to/plink2/pca/file -ped /path/to/ped/file -o /path/to/output/file
                                      [--n_exon_hops NUM_EXONS_TO_HOP] [--min_readcount MIN_READCOUNT]
                                      [--min_minor_allele_frequency MIN_MAF] [--min_group_size MIN_GROUP_SIZE]
                                      [--min_mean_usage MIN_MEAN_USAGE] [--max_mean_usage MAX_MEAN_USAGE]
                                      [--usage_range_threshold USAGE_RANGE_THRESHOLD]
                                      [--pval_threshold PVAL_THRESHOLD]

Given a (variant, sj, gene) triples, runs the splicing event type analysis to determine the class of splicing event
that .

options:
  -h, --help            show this help message and exit
  -i /path/to/input/variant/sj/gene/triples/file
                        Path to the file generated by sjqtl_as_classification_prep.py
  -isoform_quant_file /path/to/ESPRESSO/isoform/quantification/file
                        Path to the isoform quantification file generated by ESPRESSO
  -gtf /path/to/ESPRESSO/GTF/file
                        Path to the GTF file generated by ESPRESSO
  -m /path/to/mutations/file
                        Path to file generated by get_variant_matrix_QTL.py
  -pcs /path/to/plink2/pca/file
                        File with top genetic PCs generated by plink2 to use a covariates
  -ped /path/to/ped/file
                        PED file with sex of individuals to use as a covariate
  -o /path/to/output/file
                        Path to the file to write the splicing event classifications to
  --n_exon_hops NUM_EXONS_TO_HOP
                        Number of exons to hop to the left and right of a splice junction to define the transcript
                        structure window (default: 2)
  --min_readcount MIN_READCOUNT
                        Minimum number of reads spanning the transcript region to quantify transcript region usage in
                        a sample (default: 20)
  --min_minor_allele_frequency MIN_MAF
                        Minimum minor allele frequency to use for sjQTL testing (default: 0.05)
  --min_group_size MIN_GROUP_SIZE
                        Minimum number of samples (apart from 0) in the 0/0, 0/1, and 1/1 groups for a variant
                        (default: 2)
  --min_mean_usage MIN_MEAN_USAGE
                        Minimum mean splice junction usage (default: 0.05)
  --max_mean_usage MAX_MEAN_USAGE
                        Maximum mean splice junction usage (default: 0.95)
  --usage_range_threshold USAGE_RANGE_THRESHOLD
                        Minimum range of splice junction usage (default: 0.05)
  --pval_threshold PVAL_THRESHOLD
                        Maximum P value of an association to consider it valid for classifying splicing event classes
                        (default: 0.05)
```
