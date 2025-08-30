# Processing raw nanopore sequencing data

This analysis discovers and quantifies full-length transcript isoforms using our lab's [ESPRESSO](https://github.com/Xinglab/espresso) tool. This analysis is required for all downstream analysis.

## Prerequisites

* You should have already run the [Processing raw nanopore sequencing data](https://github.com/Xinglab/BDB_paper/tree/main/nanopore_data_processing) step and have analysis ready lrRNA-seq bam files.
* Have the hg38 genome fasta and the GENCODE transcript annotations ready. THey are required for running ESPRESSO. Some scripts in this step will also use them.

## Dependencies

**Tools:**

* [ESPRESSO](https://github.com/Xinglab/espresso)
* Python
* R
	* [data.table](https://cran.r-project.org/web/packages/data.table/index.html)
	* [dplyr](https://dplyr.tidyverse.org/)
	* [optparse](https://cran.r-project.org/web/packages/optparse/index.html)
	* [tidyr](https://tidyr.tidyverse.org/)
* [SQUANTI3](https://github.com/ConesaLab/SQANTI3)

## Scripts (included in this folder)

* [get_novel_transcripts.py](https://github.com/Xinglab/BDB_paper/blob/main/espresso/get_novel_transcripts.py)
* [processSQANTI3.R](https://github.com/Xinglab/BDB_paper/blob/main/espresso/processSQANTI3.R)

## Steps:

**1. Run first-pass ESPRESSO run**

Please refer to the [ESPRESSO user manual](https://github.com/Xinglab/espresso) for detailed usage information. You will need the analysis ready lrRNA-seq bam files produced by the [Processing raw nanopore sequencing data](https://github.com/Xinglab/BDB_paper/tree/main/nanopore_data_processing) step. In this first run, we run ESPRESSO with default settings.

**2. Extract all ESPRESSO novel transcripts from first-pass ESPRESSO run**

Run the script ```get_novel_transcripts.py``` to extract all ESPRESSO novel transcripts from the first-pass ESPRESSO GTF file.

Here is the usage of this python script:
```
usage: get_novel_transcripts.py [-h] -i /path/to/ESPRESSO/GTF/file -o /path/to/output/tsv

Produces a GTF file containing only novel transcripts discoverd by ESPRESSO for SQUANTI3 filtering

options:
  -h, --help            show this help message and exit
  -i /path/to/ESPRESSO/GTF/file
                        Path to the GTF file output by your first ESPRESSO run
  -o /path/to/output/tsv
                        Path to output GTF containing only ESPRESSO discovered novel transcripts
```

NOTE: there is a [known issue](https://github.com/Xinglab/espresso/blob/v1.5.0/snakemake/scripts/create_corrected_sam.py#L1002) in ESPRESSO where a few novel transcripts may not be formatted correctly. Our current advice is to filter those out. We suggest that you take the output of this step and use it to run the next step. If any transcripts give you trouble in the next step, remove them from the novel transcripts GTF file and try again. 

**3. Filter for high-confidence novel transcripts with SQUANTI3**

Run SQUANTI3 to filter for transcripts that have 5' and 3' evidence. We define 5' support as having a CAGE peak near the transcript start and 3' support as the transcript end containing a polyA motif. These rules are what were used to filter transcripts in [*Patowary et al*](https://doi-org.proxy.library.upenn.edu/10.1126/science.adh7688), which is what we use in our analyis. The command we used was the following, but please refer to the [SQUANTI3 documentation](https://github.com/ConesaLab/SQANTI3) for detailed usage instructions:

```python sqanti3_qc.py $gtf_path $annotation $genome --CAGE_peak $cage_peak --polyA_motif_list $polya -d $outdir -o $prefix --cpus $threads --report pdf```

Anything with a ```$``` prefix was replaced by the appropriate inputs. Note that ```$cage_peak``` and ```$polya``` files were provided in the SQUANTI3 repository. Specifically, CAGE-peak-supported TSSes are located here: https://github.com/ConesaLab/SQANTI3/tree/master/data/ref_TSS_annotation and polyA motifs are located here: https://github.com/ConesaLab/SQANTI3/tree/master/data/polyA_motifs.

This script will output many files, but the only one of interest is the one that ends in ```XXXXX.filtered_classification.txt```

**4. Generate final transcript GTF file**

This step creates the final GTF file containing GENCODE canonical transcripts and high confidence novel transcripts. This will be used to run the second and final pass of ESPRESSO. To accomplish this step, run ```processSQANTI3.R```. Use the ```XXXXX.filtered_classification.txt``` file generated in the previous step as the argument to the ```-s``` option. Use the GTF file output by ```get_novel_transcripts.py``` in step 2 as the argument to the ```-n``` option. Use the GENCODE GTF file that you used to run the first pass of ESPRESSO as the argument to the ```-g``` option.

Here is the usage of this R script:

```
Usage: processSQANTI3.R [options]


Options:
	-s FILE, --sqanti=FILE
		Path to SQANTI3 filtered classification file

	-n FILE, --novel_gtf=FILE
		Path to unfiltered novel transcript GTF from ESPRESSO Pass 1

	-g FILE, --gencode_gtf=FILE
		Path to reference GENCODE GTF

	-o FILE, --output=FILE
		Path to output polished GTF file for ESPRESSO pass 2

	-h, --help
		Show this help message and exit
```

**5. Run second-pass ESPRESSO run in quantification-only mode with final transcript annotations GTF file**

In this final step, run a second and final pass of ESPRESSO using the polished GTF file from the previous step. Again, you will need the analysis ready lrRNA-seq bam files produced by the [Processing raw nanopore sequencing data](https://github.com/Xinglab/BDB_paper/tree/main/nanopore_data_processing) step. In this step, ESPRESSO should be run in quantification-only mode, which means that it will not attempt to discover new transcript isoforms. This involves slightly modifying the commands used to run ESPRESSO. Specifically, you need to:

	1. run ESPRESSO S with the GTF from step 4 and the added parameter --read_ratio_cutoff 2
	2. run ESPRESSO C the same as before
	3. run ESPRESSO Q with the GTF from step 4 and the added parameter --read_ratio_cutoff 2

The output of this step will be the final transcript quantifications for all samples in the cohort.
