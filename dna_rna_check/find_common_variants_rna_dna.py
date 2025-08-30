'''
Author: David Wu (Xing Lab)
Date: 2024.08.07

This is a script designed to compare the variants found by longcallR on long read RNA seq data
from a sample with WGS data from a panel of samples. This script requires bcftools. Our script will produce
N output files, one for each sample with WGS data. Each output file contains the variants shared
between the long read RNA seq vcf file and a given WGS vcf file.
'''


# Load required packages
import argparse
import os
import subprocess
import sys
from tqdm import *


def main():
    message = """Runs bcftools isec on vcf file from longcallr and a panel of vcf files of WGS data. Produces vcf output files in the format of {rna_sample}_{wgs_sample}.vcf,
              which contain the number of shared variants between the longcallr vcf for sample {rna_sample} and the WGS vcf for sample {wgs_sample}. Assuming that your cohort
              has n samples, this script will output n files in your current working directory, each named [rna_sample]_[wgs_sample].vcf, which contains the variants that were 
              called in the RNA variant calls of [rna_sample] and the DNA variant calls of [dna_sample]."""
    parser = argparse.ArgumentParser(description=message)

    # Add arguments to parser
    parser.add_argument('-i', metavar='/path/to/input/longcallr/vcf', required=True,
        help='Path to VCF file of long read RNA seq data produced by longcallr. Must be bgzipped and tabix indexed')
    parser.add_argument('-s', metavar='Name of sample for which the long read RNA seq was performed', required=True,
        help='Name of sample for which the long read RNA seq was performed.')
    parser.add_argument('-d', metavar='/path/to/WGS/vcf/directory', required=True,
        help='''Path to directory containing WGS VCF files of samples in your population. Please ensure that this directory contains only vcfs you want to include in the analysis and nothing else.
             Please also ensure each vcf in this directory is in the format of {SAMPLE_NAME}.vcf or {SAMPLE_NAME}.vcf.gz. Note that {SAMPLE_NAME} cannot contain a "."''')

    # Parse command-line arguments
    args = parser.parse_args()
    rna_vcf, rna_sample, wgs_dir = args.i, args.s, args.d

    # Get all WGS VCF files and exclude tbi files since there might be tbis
    all_wgs_files = [file for file in os.listdir(wgs_dir) if not file.endswith('.tbi')]

    # Run bcftools isec for each WGS sample
    for wgs_file in tqdm(all_wgs_files):
        wgs_sample = wgs_file.split('.')[0]
        isec_cmd = f'bcftools isec -o {rna_sample}_{wgs_sample}.vcf -n=2 -w1 {rna_vcf} {wgs_dir}/{wgs_file}'
        subprocess.run(isec_cmd, shell=True, check=True)


if __name__ == '__main__':
    main()
