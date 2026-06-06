'''
Author: David Wu (Xing Lab)
Date: 2025.07.15

This script prepares the variants in the output of postprocess_as_sj_usage_results.py into VCF
files that are compatible with SpliceAI 
'''


# Load required packages
import argparse
import os
import pandas as pd
from tqdm import *


# Ensure that the inputs provided are nonnegative
def nonnegative(numeric_type):
    def require_positive(value):
        try:
            number = numeric_type(value)
        except:
            raise argparse.ArgumentTypeError(f"Input {value} must be a nonnegative number.")

        if number < 0:
            raise argparse.ArgumentTypeError(f"Number {value} must be nonnegative.")
        return number
    return require_positive


# Split list into evenly sized chunks
def chunks(lst, n):
    """Yield successive n-sized chunks from lst."""
    for i in range(0, len(lst), n):
        yield lst[i:i + n]


# Write variants to VCF file
def write_vcf_file(filename, variants, header_lines_final):
    """
    Write a VCF file with the given variants.
    
    Parameters:
    filename (str): Name of the output VCF file.
    variants (list): List of variant dictionaries, with keys:
                     'chrom', 'pos', 'id', 'ref', 'alt', 'qual', 'filter', 'info'
    """ 
    # Write output VCF
    with open(filename, 'w') as f:
        for line in header_lines_final:
            f.write(line)
        
        # Write variant data
        for variant in variants:
            line = f"{variant['chrom']}\t{variant['pos']}\t{variant['id']}\t{variant['ref']}\t{variant['alt']}\t{variant['qual']}\t{variant['filter']}\t{variant['info']}\t{variant['format']}\t{variant['sample']}"
            f.write(line + '\n')
    
    print(f"VCF file written: {os.path.abspath(filename)}")


def main():
    message = """Prepares variants in the output of postprocess_as_sj_usage_results.py into VCFs that are compatible with SpliceAI"""
    parser = argparse.ArgumentParser(description=message)

    # Add arguments to parser
    parser.add_argument('-i', metavar='/path/to/input/file', required=True,
        help='File output by postprocess_as_sj_usage_results.unphased.py')
    parser.add_argument('-hf', metavar='/path/to/vcf/header/file', required=True,
        help='File containing VCF header to use for output VCFs')
    parser.add_argument('-o', metavar='/path/to/output/vcf/directory', required=True,
        help='Path to output vcf file directory')
    parser.add_argument('--chunksize', metavar='CHUNK_SIZE', default=1000, type=nonnegative(int),
        help='Number of variants per VCF file (default: 1000)')

    # Parse command-line arguments
    args = parser.parse_args()
    input_file, output_dir, header_file, CHUNKSIZE = args.i, args.o, args.hf, args.chunksize

    print(f"Chunk size: {CHUNKSIZE}")

    # Read in input file
    df = pd.read_csv(input_file, sep='\t').dropna(subset=['Variant'])
    variants = sorted(list(set(df["Variant"])))

    # Process all variants
    print("Processing input variants...")
    variants_to_score = list()
    for variant in tqdm(variants):
        # Create a dummy VCF entry for each variant
        tokens = variant.split(':')
        chrom = tokens[0]
        pos = tokens[1]
        ref = tokens[2]
        alt = tokens[3]
        dict_to_add = {
            'chrom': chrom,
            'pos': int(pos),
            'id': '.',
            'ref': ref,
            'alt': alt,
            'qual': '100',
            'filter': 'PASS',
            'info': 'AF=0.5',
            'format' : 'GT:AD:DP:GQ:PGT:PID:PL',
            'sample' : '0/0:77,0:77:0:.:.:.'
        }
        variants_to_score.append(dict_to_add)

    # Read in header lines
    header_lines = list()
    with open(header_file) as f:
        header_lines = f.readlines()
        
    header_lines_final = list()
    for header_line in header_lines:
        header_lines_final.append(header_line.replace('  ', '\t'))

    # Write output VCFs
    print("Writing output...")
    counter = 0
    for chunk in chunks(variants_to_score, 1000):
        write_vcf_file(f'{output_dir}/spliceai_input.{counter}.vcf', chunk, header_lines_final)
        counter += 1
    print("Done")


if __name__ == '__main__':
    main()
