'''
Author: David Wu (Xing Lab)
Date: 2024.08.07

This is a script designed to check the best match WGS sample for a long read RNA seq sample 
using the output of find_common_variants_rna_dna.py. For each long read RNA sample, prints out 
WGS sample that best matches with the RNA sample.
'''


# Load required packages
import argparse
import collections
import os
from tqdm import *


def main():
    message = """Finds the best match WGS sample for a long read RNA seq sample 
              using the output of find_common_variants_rna_dna.py. Prints the best matching DNA sample for each RNA sample."""
    parser = argparse.ArgumentParser(description=message)

    parser.add_argument('-d', metavar='/path/to/directory/with/find_common_variants_rna_dna.py/output/files', required=True,
        help='Directory containing all outputs of find_common_variants_rna_dna.py')

    # Parse command-line arguments
    args = parser.parse_args()
    INPUT_DIR = args.d

    # Get all output files and calculate match score (num variants that overlap between them)
    print("Reading in input files...")
    all_files = os.listdir(INPUT_DIR)
    sample_to_match_score_dict = collections.defaultdict(dict)
    for file in tqdm(all_files):
        file_tokens = file.split('.')[0].split('_')
        rna_sample = file_tokens[0]
        wgs_sample = file_tokens[1]
        num_overlaps = len([line for line in open(f"{INPUT_DIR}/{file}") if line[0] != '#'])
        sample_to_match_score_dict[rna_sample][wgs_sample] = num_overlaps

    # Find matches and print them out
    print("Match results:")
    for sample in sample_to_match_score_dict:
        match_scores_list = list(sample_to_match_score_dict[sample].items())
        match_scores_list = sorted(match_scores_list, key=lambda x : x[-1], reverse=True)
        best_match = match_scores_list[0][0]
        print(f"RNA data for sample {sample} matches best with WGS sample {best_match}")


if __name__ == '__main__':
    main()
    