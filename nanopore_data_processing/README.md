# Processing raw nanopore sequencing data

This analysis processes raw nanopore sequencing data into bam files. This analysis is required for all downstream analyses. 

## Dependencies

**Tools:**

* [dorado](https://github.com/nanoporetech/dorado)
* [minimap2](https://github.com/lh3/minimap2)
* [samtools](https://www.htslib.org/)

## Steps:

**1. Basecall/demultiplex raw nanopore sequencing data**

Use dorado to demultiplex and basecall your raw nanopore sequencing data as applicable. Please refer to the dorado user manual for exact commands and options to use for your sequencing data. We used the super high accuracy model for basecalling to get the most accurate basecalls. Importantly, make sure to have dorado produce fastq files as output. Also ensure to have one fastq file per sample.

**2. Map basecalled reads to reference genome with minimap2**

We use minimap2 to map lrRNA-seq reads to the hg38 reference genome. Specifically, we use the following command on each sample's FASTQ (which is produced from the previous step):

```minimap2 -ax splice --secondary=no --junct_bed junctions.bed hg38.fasta ***BASECALLED SAMPLE FASTQ FILE*** -o ***OUTPUT SAM FILE***```

where ```hg38.fasta``` is the hg38 reference human genome FASTA file (in our analysis, we used https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz) and ```junctions.bed``` is a file containing all annotated GENCODE splice junctions. This file can be created with the following command:

```paftools.js gff2bed anno.gff > junctions.bed```

where ```anno.gff``` is the GENCODE gff file. In our analysis, we used the GENCODE v44 primary assembly comprehensive gene annotations, which can be found here: https://www.gencodegenes.org/human/release_44.html

**3. Convert minimap2 SAMs to sorted and indexed bam files**

Lastly, for each SAM file output by minimap2 in the previous step, run the following commands to convert it to a sorted and index BAM file for downstream analysis

```samtools sort -o ***BAM FILE*** ***SAM FILE***```

```samtools index ***BAM FILE***```

After the end of this analysis, you should have one BAM file and one BAM index file (a BAI file) for each sample in your cohort. These files will be used in downstream analysis.

IMPORTANT NOTE: please have your bam/bai files named in the following way:

```{sample}.bam``` and ```{sample}.bam.bai```

where ```{sample}``` is a sample ID/name that consists of ONLY alphanumeric characters. This will prevent problems in the later pipelines.
