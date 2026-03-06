# GTEx sQTL overlap analysis

This analysis compares sjQTLs discovered from lrRNA-seq data to GTEx sQTLs.

## Prerequisites

* You should have run the [sjQTL mapping](https://github.com/Xinglab/BDB_paper/blob/main/common_splicing_variant_analysis/sjqtl_mapping) analysis and have sjQTL results from that analysis
* You should have run the first step of the [sjQTL event classification](https://github.com/Xinglab/BDB_paper/tree/main/common_splicing_variant_analysis/sjqtl_event_classification) analysis and have a list of independent sjQTL signals

## Dependencies

**Tools:**

* Python
    * [pandas](https://pandas.pydata.org/)
    * [pyarrow](https://arrow.apache.org/docs/python/index.html)
    * [tqdm](https://github.com/tqdm/tqdm)

## Scripts (included in this folder)

* [get_all_tested_introns_gtex_per_tissue.py](https://github.com/Xinglab/BDB_paper/blob/main/common_splicing_variant_analysis/gtex_sqtl_overlap/get_all_tested_introns_gtex_per_tissue.py)
* [get_gtex_sQTL_overlap.py](https://github.com/Xinglab/BDB_paper/blob/main/common_splicing_variant_analysis/gtex_sqtl_overlap/get_gtex_sQTL_overlap.py)

## Databases

* [GTEx](https://gtexportal.org/home/)
    * GTEx significant sQTLs (across tissues)
      * Download them [here](https://storage.googleapis.com/adult-gtex/bulk-qtl/v10/single-tissue-cis-qtl/GTEx_Analysis_v10_sQTL.tar)
    * GTEx all tested sQTLs (across tissues)
      * Download them [here](https://console.cloud.google.com/storage/browser/gtex-resources/GTEx_Analysis_v10_QTLs/GTEx_Analysis_v10_sQTL_all_associations?pageState=(%22StorageObjectListTable%22:(%22f%22:%22%255B%255D%22))&invt=Abt4kg) 
    * Note that these are from the GTEx v10 release used in the paper. You may want to find updated files for later releases as they come out.

## Steps:

**1. Get all tested GTEx introns per tissue and overall**

First, we must get all GTEx introns (same as splice junctions in our sjQTL analysis) tested for their potential to be sQTLs. After downloading all tested GTEx sQTLs, you will see that there is one parquet file per tissue containing all tested sQTLs for that tissue. On each of these files, run the script ```get_all_tested_introns_gtex_per_tissue.py``` to extract a list of all introns tested for their potential to be an sQTL in that tissue. Make sure that the output file (specified by the ```-o``` option) you specify has a ```.txt``` suffix.

Here is the usage of this python script:

```
usage: get_all_tested_introns_gtex_per_tissue.py [-h]
                                                -i /path/to/GTEx/parquet/file
                                                -o /path/to/output/file

Extract all introns tested for a given GTEx sQTL parquet file

options:
  -h, --help            show this help message and exit
  -i /path/to/GTEx/parquet/file
                        Path to parquet file containing tissue sQTL
                        association information from GTEx
  -o /path/to/output/file
                        Path to the output file
```

After running this on all tissues, collect the resulting files into one directory. Also move all the parquet files containing all significant GTEx sQTLs into that directory for use in the next step.

**2. Perform GTEx sQTL overlap analysis**

With the output of the previous step and all signficiant GTEx sQTLs, run the script ```get_gtex_sQTL_overlap.py``` to see the overlap between splice junctions discovered in the sjQTL analysis using lrRNA-seq data and GTEx sQTLs. Please use the directory containing the outputs from the last step and all the GTEx significant sQTLs as the argument to the ```-gtex_data_dir``` option. Results from the ```collate_QTL_results.py``` of the [sjQTL mapping](https://github.com/Xinglab/BDB_paper/tree/main/common_splicing_variant_analysis/sjqtl_mapping) and ```get_independent_signals.py``` scripts of the [sjQTL event classification](https://github.com/Xinglab/BDB_paper/tree/main/common_splicing_variant_analysis/sjqtl_event_classification) analysis should be used as input to the ```-all_sjQTLs``` and ```-sig_sjQTLs``` options of ```get_gtex_sQTL_overlap.py```, respectively.

Here is the usage of this python script:

```
usage: get_gtex_sQTL_overlap.py [-h] -all_sjQTLs /path/to/all/sjQTLs/data
                                -sig_sjQTLs /path/to/significant/sjQTLs/data
                                -gtex_data_dir /path/to/GTEx/dir
                                -o /path/to/output/file

Find overlap and nonoverlap between long-read sjQTL SJs and GTEx introns with significant variant associations

options:
  -h, --help            show this help message and exit
  -all_sjQTLs /path/to/all/sjQTLs/data
                        Path to the output of collate_QTL_results.py
                        representing all tested SJs in sjQTL analysis
  -sig_sjQTLs /path/to/significant/sjQTLs/data
                        Path to the output of get_independent_signals.py
                        representing independent sjQTL signals
  -gtex_data_dir /path/to/GTEx/dir
                        Path to directory containing significant GTEx sQTLs
                        parquet files and files generated from
                        get_all_tested_introns_gtex_per_tissue.py
  -o /path/to/output/file
                        Output TSV file to write results to
```

This script will print sjQTL and GTEx sQTL splice junction overlap information per tissue and across all tissues. It will also write the union of the GTEx sQTL and sjQTL splice junction results to the file specified by the ```-o``` option with information about which analysis that particular sQTL/sjQTL splice junction was significant in. 
