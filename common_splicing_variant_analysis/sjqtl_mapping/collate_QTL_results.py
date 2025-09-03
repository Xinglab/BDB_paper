'''
Author: David Wu (Xing Lab)
Date: 2025.07.15

Collate sjQTL results into one file and FDR correct them
'''


# Load required packages
import argparse
import collections
import os
import pandas as pd
import statsmodels
import statsmodels.api as sm
from tqdm import *


def main():
    message = """Collates the results of multiple batch QTL results togeather"""
    parser = argparse.ArgumentParser(description=message)

    parser.add_argument('--QTL_results_dir', metavar='/path/to/QTL/results/dir', required=True,
        help='Path to the directory containing all QTL results')
    parser.add_argument('-o', metavar='/path/to/output/file', required=True,
        help='File to write final results to')

    # Parse command-line arguments
    args = parser.parse_args()

    # MAKE SURE NOTHING ELSE IS IN THIS DIRECTORY
    INPUT_DIR = args.QTL_results_dir

    outfile = args.o

    # Get all results files
    all_tsvs = [element for element in os.listdir(INPUT_DIR)]

    # Read in each results file and add it to list_of_dfs
    list_of_dfs = list()
    for tsv in tqdm(all_tsvs):
        df = pd.read_csv(f"{INPUT_DIR}/{tsv}", sep='\t')
        list_of_dfs.append(df)

    # Concat all results dfs into one
    final_df = pd.concat(list_of_dfs)

    # Make new column for absolute value of the unnormalized coefficient
    final_df['Absolute Unnormalized Coefficient'] = [abs(element) for element in final_df['Unnormalized Coefficient']]

    # Drop one of the p value columns as it is redundant
    final_df.drop(columns=['Normalized P Value'], inplace=True)

    # Rename the other p value column into just "P Value"
    final_df.rename(columns={'Unnormalized P Value': 'P Value'}, inplace=True)

    # Sort results by raw p value
    final_df.sort_values(by=['P Value', 'Absolute Unnormalized Coefficient'], ascending=[True, False], inplace=True)

    # FDR correction
    final_df['Adjusted P Value'] = list(statsmodels.stats.multitest.fdrcorrection([pval for pval in final_df['P Value']]))[1]

    # Write to output file
    final_df.to_csv(outfile, sep='\t', index=False)


if __name__ == "__main__":
    main()

