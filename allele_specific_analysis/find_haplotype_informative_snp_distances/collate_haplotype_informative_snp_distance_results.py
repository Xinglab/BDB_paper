# Load required packages
import argparse
import collections
import os
import pandas as pd
from tqdm import *


def main():
    message = """Collates the results of haplotype informative snp distances for allele specific splice junctions"""
    parser = argparse.ArgumentParser(description=message)

    parser.add_argument('--results_dir', metavar='/path/to/haplotype/informative/snp/distance/results/dir', required=True,
        help='Path to the directory containing all haplotype informative snp distances for allele specific splice junctions')
    parser.add_argument('-o', metavar='/path/to/output/file', required=True,
        help='File to write final results to')

    # Parse command-line arguments
    args = parser.parse_args()

    # MAKE SURE NOTHING ELSE IS IN THIS DIRECTORY
    INPUT_DIR = args.results_dir
    outfile = args.o

    print("Combining all result files...")
    # Get all results files
    all_results_files = [element for element in os.listdir(INPUT_DIR)]
    
    sample_to_sj_to_variant_to_distances = collections.defaultdict(lambda : collections.defaultdict(lambda : collections.defaultdict(list)))
    for file in tqdm(all_results_files):
        with open(f"{INPUT_DIR}/{file}") as f:
            f.readline()
            for line in f:
                tokens = line.strip().split('\t')
                sample = tokens[0]
                sj = tokens[1]
                snp = tokens[3]
                distance = int(tokens[4])
                if snp != '-1':
                    sample_to_sj_to_variant_to_distances[sample][sj][snp].append(distance)

    df_dict = collections.defaultdict(list)
    for sample in tqdm(sample_to_sj_to_variant_to_distances):
        for sj in sample_to_sj_to_variant_to_distances[sample]:
            for snp in sample_to_sj_to_variant_to_distances[sample][sj]:
                distance = min(sample_to_sj_to_variant_to_distances[sample][sj][snp])
                df_dict['Sample'].append(sample)
                df_dict['Splice Junction'].append(sj)
                df_dict['Haplotype Informative SNP'].append(snp)
                df_dict['Distance to Splice Junction'].append(distance)

    df = pd.DataFrame.from_dict(df_dict)
    df.to_csv(outfile, sep='\t', index=False)
    print('DONE')


if __name__ == '__main__':
    main()
