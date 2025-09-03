#!/bin/bash
set -euo pipefail

# Author: David Wu (Xing Lab)
# Date: 2025.07.15

# Function to display usage information
usage() {
    echo "Usage: $0 [-h] -v <vcf_path> -b <rnaseq_bam> -f <reference_fasta> -n <sample_name> [-t <threads>]"
    echo
    echo "Description:"
    echo "  Integrates whole-genome sequencing (WGS) variant data with long-read RNA sequencing data to phase long-read"
    echo "  RNA sequencing reads."
    echo
    echo "  This script will generate two output BAM files, representing long-read RNA-seq of the sample's two haplotypes,"
    echo "  and a log file with some statistics on the phasing"
    echo
    echo "Required Arguments:"
    echo "  -v, --variants-vcf     : Path to the sample's WGS variants (VCF file)"
    echo "  -b, --rnaseq-bam       : Path to the sample's long-read RNA-seq BAM file"
    echo "  -f, --reference-fasta  : Path to the human genome reference FASTA"
    echo "  -n, --sample-name      : Name of the sample (will be used for output files)"
    echo
    echo "Optional Arguments:"
    echo "    -h,  --help              : Display this help message"
    echo "    -t,  --threads           : Number of threads to use (default: 4)"
    exit 1
}

# Function to check if a file exists
check_file() {
    if [ ! -f "$1" ]; then
        echo "Error: File $1 does not exist"
        exit 1
    fi
}

# Initialize variables
vcf_path=""
rnaseq_bam=""
reference_fasta=""
sample_name=""
threads=4  # Default thread count

# Parse command line arguments
while [[ $# -gt 0 ]]; do
    case $1 in
        -h|--help)
            usage
            ;;
        -v|--variants-vcf)
            vcf_path="$2"
            shift 2
            ;;
        -b|--rnaseq-bam)
            rnaseq_bam="$2"
            shift 2
            ;;
        -f|--reference-fasta)
            reference_fasta="$2"
            shift 2
            ;;
        -n|--sample-name)
            sample_name="$2"
            shift 2
            ;;
        -t|--threads)
            threads="$2"
            shift 2
            ;;
        *)
            echo "Error: Unknown parameter $1"
            usage
            ;;
    esac
done

# Check if all required arguments are provided
if [ -z "$vcf_path" ] || [ -z "$rnaseq_bam" ] || [ -z "$reference_fasta" ] || \
   [ -z "$sample_name" ]; then
    echo "Error: Missing required arguments"
    usage
fi

# Validate thread count
if ! [[ "$threads" =~ ^[0-9]+$ ]] || [ "$threads" -lt 1 ]; then
    echo "Error: Thread count must be a positive integer"
    exit 1
fi

# Check if all input files exist
echo "Checking input files..."
check_file "$vcf_path"
check_file "$rnaseq_bam"
check_file "$reference_fasta"

# Check if required tools are installed
for tool in bcftools tabix whatshap; do
    if ! command -v $tool &> /dev/null; then
        echo "Error: $tool is required but not installed"
        exit 1
    fi
done

# Get all autosomal heterozygous variants in the sample
echo "Subset sample variants to autosomal heterozygous variants..."
bcftools view -m2 -M2 -g het -r chr1,chr2,chr3,chr4,chr5,chr6,chr7,chr8,chr9,chr10,chr11,chr12,chr13,chr14,chr15,chr16,chr17,chr18,chr19,chr20,chr21,chr22,chrX -o ${sample_name}.het_variants.vcf.gz $vcf_path
tabix -p vcf ${sample_name}.het_variants.vcf.gz

# Phase VCF using long read sequencing reads with whatshap
echo "Phasing autosomal heterozygous variants..."
whatshap phase --ignore-read-groups -o ${sample_name}.whatshap.vcf --reference=$reference_fasta ${sample_name}.het_variants.vcf.gz $rnaseq_bam
bcftools norm -d all -O u -N ${sample_name}.whatshap.vcf | bcftools view -p -o ${sample_name}.phased.vcf.gz
tabix -p vcf ${sample_name}.phased.vcf.gz

# Remove intermediate files
rm ${sample_name}.het_variants.vcf.gz*
rm ${sample_name}.whatshap.vcf

echo "Analysis complete. Results saved to the following file: ${sample_name}.phased.vcf.gz"
