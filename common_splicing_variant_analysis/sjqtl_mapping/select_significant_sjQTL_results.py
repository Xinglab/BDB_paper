'''
Author: David Wu (Xing Lab)
Date: 2025.07.15

This script filters the sjQTL results to those that we consider significant. Significance is defined to be those results that have
an FDR below a user defined threshold (default: 0.05) and also have an effect size that is above a user defined threshold (default: 0.05). 
This script will output the significant results to another tsv file similiar to the format of the input sjQTL results.
'''

# Load required packages
import argparse
import pandas as pd


# Ensure that the inputs provided are positive floats between 0 and 1
def check_0_to_1_input(numeric_type):
    def test_0_to_1_input(value):
        try:
            number = numeric_type(value)
        except:
            raise argparse.ArgumentTypeError(f"This argument must be a positive number.")

        if number < 0 or number > 1:
            raise argparse.ArgumentTypeError(f"This argument must be a positive number between 0 and 1, inclusive.")
        return number
    return test_0_to_1_input


def main():
    message = """This script filters the sjQTL results to those that we consider significant. Significance is defined to be those results that have
                 an FDR below a user defined threshold (default: 0.05) and also have an effect size that is above a user defined threshold (default: 0.05). """
    parser = argparse.ArgumentParser(description=message)

    # Add arguments to parser
    parser.add_argument('-i', metavar='/path/to/sjQTL/full/results/tsv', required=True,
        help='Path to the tsv file output of collate_QTL_results.py (the full sjQTL results tsv)')
    parser.add_argument('-FDR', metavar='FDR_THRESHOLD', default=0.05, type=check_0_to_1_input(float),
        help='FDR threshold to consider an association significant (default: 0.05)')
    parser.add_argument('-effect_size', metavar='Effect Size Threshold', default=0.05, type=check_0_to_1_input(float),
        help='Minimum absolute effect size of a variant to consider association significant (default: 0.05)')
    parser.add_argument('-o', metavar='/path/to/sjQTL/signficiant/results/tsv', required=True,
        help='Path to output tsv that will contain only signficiant sjQTL associations')

    # Parse command-line arguments
    args = parser.parse_args()
    input_tsv, fdr_threshold, effect_size_threshold, output_tsv = args.i, args.FDR, args.effect_size, args.o

    print(f"FDR Threshold: {fdr_threshold}")
    print(f"Effect Size Threshold: {effect_size_threshold}")

    results_df = pd.read_csv(input_tsv, sep='\t')
    results_df = results_df.loc[results_df['Adjusted P Value'] <= fdr_threshold]
    results_df = results_df.loc[results_df['Absolute Unnormalized Coefficient'] >= effect_size_threshold]
    results_df.to_csv(output_tsv, sep='\t')

if __name__ == "__main__":
    main()