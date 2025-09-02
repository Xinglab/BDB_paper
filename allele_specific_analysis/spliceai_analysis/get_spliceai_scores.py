'''
Author: David Wu (Xing Lab)
Date: 2024.08.07

This script collects SpliceAI scores for variants run through SpliceAI 
'''


# Load required packages
import argparse
import os
from tqdm import *


def main():
    message = """Collects SpliceAI scores for variants run through SpliceAI """
    parser = argparse.ArgumentParser(description=message)

    # Add arguments to parser
    parser.add_argument('-i', metavar='/path/to/SpliceAI/output/vcfs/dir', required=True,
        help='Directory containing all VCF files output by SpliceAI. Make sure nothing else is in this directory')
    parser.add_argument('-o', metavar='/path/to/output/SpliceAI/scores/file', required=True,
        help='Output file to write variant SpliceAI scores to')

    # Parse command-line arguments
    args = parser.parse_args()
    input_dir, output_file = args.i, args.o
    
    # Process all input files
    print("Reading input files...")
    all_spliceai_annotation_files = os.listdir(input_dir)

    # Open output file
    output_fd = open(output_file, 'w+')
    output_fd.write(f"variant\tchange\tscore\tposition\n")

    for spliceai_file in tqdm(all_spliceai_annotation_files):
        with open(f"{input_dir}/{spliceai_file}") as f:
            for line in f:
                if line[0] == '#':
                    continue
                else:
                    # Parse out variant info
                    tokens = line.strip().split()
                    chrom = tokens[0]
                    pos = tokens[1]
                    ref = tokens[3]
                    alt = tokens[4]

                    variant = f"{chrom}:{pos}:{ref}:{alt}"
                    
                    # Parse out spliceai data
                    spliceai_metadata = tokens[7]
                    spliceai_metadata_tokens = spliceai_metadata.split(';')
                    
                    if len(spliceai_metadata_tokens) > 1:
                        spliceai_str = spliceai_metadata_tokens[1]
                        assert spliceai_str.startswith("SpliceAI")
                        spliceai_tokens = spliceai_str.split('|')
        
                        # Get all scores and positions for all annotations with a score for the variant
                        index = 0
                        while index < len(spliceai_tokens):
                            spliceai_token = spliceai_tokens[index]
                            if spliceai_token.startswith('ENST'):
                                index += 1
                                DS_AG = float(spliceai_tokens[index]) if spliceai_tokens[index] != '.' else -1
                                index += 1
                                DS_AL = float(spliceai_tokens[index]) if spliceai_tokens[index] != '.' else -1
                                index += 1
                                DS_DG = float(spliceai_tokens[index]) if spliceai_tokens[index] != '.' else -1
                                index += 1
                                DS_DL = float(spliceai_tokens[index]) if spliceai_tokens[index] != '.' else -1
                                index += 1
                                DP_AG = int(spliceai_tokens[index]) if spliceai_tokens[index] != '.' else -1
                                index += 1
                                DP_AL = int(spliceai_tokens[index]) if spliceai_tokens[index] != '.' else -1
                                index += 1
                                DP_DG = int(spliceai_tokens[index]) if spliceai_tokens[index] != '.' else -1
                                index += 1
                                DP_DL = int(spliceai_tokens[index].split(',')[0]) if spliceai_tokens[index].split(',')[0] != '.' else -1
                                index += 1

                                if DS_AG != -1:
                                    output_fd.write(f"{variant}\tAG\t{DS_AG}\t{DP_AG}\n")
                                if DS_AL != -1:
                                    output_fd.write(f"{variant}\tAL\t{DS_AL}\t{DP_AL}\n")
                                if DS_DG != -1:
                                    output_fd.write(f"{variant}\tDG\t{DS_DG}\t{DP_DG}\n")
                                if DS_DL != -1:
                                    output_fd.write(f"{variant}\tDL\t{DS_DL}\t{DP_DL}\n")
                            else:
                                index += 1
    output_fd.close()


if __name__ == '__main__':
    main()
