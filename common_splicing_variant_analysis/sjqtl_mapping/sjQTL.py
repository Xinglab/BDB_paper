'''
Author: David Wu (Xing Lab)
Date: 2025.07.15

Runs sjQTL analysis on a chunk of (variant, splice junction) pairs
'''


# Load required packages
import argparse
import collections
import math
import numpy as np
import pandas as pd
import statistics
import statsmodels.api as sm
from multiprocessing import Pool
from tqdm import *


# Ensure that the inputs provided are nonnegative integers
def check_group_size(value):
    ivalue = int(value)
    if ivalue < 1:
        raise argparse.ArgumentTypeError("This argument must be a positive integer value.")
    return ivalue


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


def normalize_data(data):
    """
    Normalize a dataset to have mean 0 and variance of 1.

    Parameters:
    data (array-like): Input dataset

    Returns:
    numpy.ndarray: Normalized dataset with variance of 1
    """
    # Convert to numpy array if not already
    data_array = np.array(data)

    # Calculate current variance
    current_variance = np.var(data_array)

    # If variance is 0 or close to 0, we cannot normalize
    if np.isclose(current_variance, 0):
        raise ValueError("Cannot normalize dataset with zero variance")

    # Calculate scaling factor
    scaling_factor = np.sqrt(1/current_variance)

    # Center the data by subtracting mean
    centered_data = data_array - np.mean(data_array)

    # Scale the centered data to have variance of 1
    normalized_data = centered_data * scaling_factor

    return normalized_data


def process_chunk(chunk_pairs):
    """Process a chunk of variant-splice junction pairs"""

    # Will store results
    results = []

    # Get global variables
    global shared_mutation_df
    global shared_splice_junction_usage
    global shared_pc_covariates
    global shared_sex_covariates
    global MIN_TOTAL_ALLELE_COUNT
    global MIN_GROUP_SIZE
    global MIN_MEAN_USAGE
    global MAX_MEAN_USAGE
    global USAGE_RANGE_THRESHOLD

    # Process each (variant, sj) pair
    for variant, sj in chunk_pairs:
        # Get mutation and splice junction usage data
        mutation_series = shared_mutation_df.loc[variant].dropna()
        sj_series = shared_splice_junction_usage.loc[sj].dropna()

        # Get shared individuals in both mutation and splice junction data
        common_individuals = list(set(mutation_series.index) & set(sj_series.index))

        # Subset mutation data to common_individuals
        mutation_series = mutation_series.loc[common_individuals]

        # Get the counts of 0/0, 0/1, and 1/1 individuals
        dosage_list = mutation_series.tolist()
        hom_ref_count = dosage_list.count(0)
        het_count = dosage_list.count(1)
        hom_alt_count = dosage_list.count(2)

        # Remove 0/0 individuals if there is and nonzero number of them but there is less than MIN_GROUP_SIZE of them
        if hom_ref_count != 0 and hom_ref_count < MIN_GROUP_SIZE:
            mutation_series = mutation_series[mutation_series != 0]

        # Remove 0/1 individuals if there is and nonzero number of them but there is less than MIN_GROUP_SIZE of them
        if het_count != 0 and het_count < MIN_GROUP_SIZE:
            mutation_series = mutation_series[mutation_series != 1]

        # Remove 1/1 individuals if there is and nonzero number of them but there is less than MIN_GROUP_SIZE of them
        if hom_alt_count != 0 and hom_alt_count < MIN_GROUP_SIZE:
            mutation_series = mutation_series[mutation_series != 2]

        # List of individuals to use for the analysis
        individuals_to_use = mutation_series.index.tolist()

        # Get the counts of 0/0, 0/1, and 1/1 individuals again
        dosage_list = mutation_series.tolist()
        hom_ref_count = dosage_list.count(0)
        het_count = dosage_list.count(1)
        hom_alt_count = dosage_list.count(2)

        # Filter for MIN_GROUP_SIZE requirement
        if (
                (hom_ref_count >= MIN_GROUP_SIZE and het_count >= MIN_GROUP_SIZE) or
                (hom_ref_count >= MIN_GROUP_SIZE and hom_alt_count >= MIN_GROUP_SIZE) or
                (het_count >= MIN_GROUP_SIZE and hom_alt_count >= MIN_GROUP_SIZE)
           ):

            # Get sj usage data
            sj_usage_list = sj_series.loc[individuals_to_use].tolist()

            # Get mean and range of splice junction usages
            mean_usage = statistics.mean(sj_usage_list)
            usage_range = max(sj_usage_list) - min(sj_usage_list)

            # SJ usage filters
            if mean_usage >= MIN_MEAN_USAGE and mean_usage <= MAX_MEAN_USAGE and usage_range > USAGE_RANGE_THRESHOLD:
                # Get the total number of alleles in the population, which is simply 2 * the number of patients
                num_total_alleles = len(individuals_to_use) * 2

                # Get the total number of reference and alternative alleles for the population
                num_alt_alleles = mutation_series.sum()
                num_ref_alleles = num_total_alleles - num_alt_alleles

                # MAF filter for both the ref and alt alleles
                if num_alt_alleles >= MIN_TOTAL_ALLELE_COUNT and num_ref_alleles >= MIN_TOTAL_ALLELE_COUNT:
                    # Get independent variable
                    dosage = mutation_series.rename('Variant')

                    # Get covariates
                    pc_covariates = shared_pc_covariates.loc[individuals_to_use]
                    sex_covariates = shared_sex_covariates.loc[individuals_to_use]

                    # Make predictors matrix
                    predictors = pd.concat([dosage, pc_covariates, sex_covariates], axis=1)

                    # Normalize SJ Usage
                    sj_usage_normalized_list = list(normalize_data(sj_usage_list))

                    # Run OLS on normalized SJ Usage data
                    x = sm.add_constant(predictors)
                    y = sj_usage_normalized_list
                    normalized_lr = sm.OLS(y, x).fit()

                    # Run OLS on unnormalized SJ usage data
                    y = sj_usage_list
                    unnormalized_lr = sm.OLS(y, x).fit()

                    if len(normalized_lr.params) > 1 and not math.isnan(normalized_lr.pvalues['Variant']):
                        results.append({
                            'Variant': variant,
                            'Splice Junction': sj,
                            '# Homozygous Ref': hom_ref_count,
                            '# Heterozygous': het_count,
                            '# Homozygous Alt': hom_alt_count,
                            'Normalized Coefficient': normalized_lr.params['Variant'],
                            'Normalized Coefficient SE': normalized_lr.bse['Variant'],
                            'Normalized P Value': normalized_lr.pvalues['Variant'],
                            'Unnormalized Coefficient': unnormalized_lr.params['Variant'],
                            'Unnormalized Coefficient SE': unnormalized_lr.bse['Variant'],
                            'Unnormalized P Value': unnormalized_lr.pvalues['Variant']
                        })
    return results


def chunks(lst, n):
    """Yield successive n-sized chunks from lst."""
    for i in range(0, len(lst), n):
        yield lst[i:i + n]


def main():
    message = """Runs sjQTL analysis on a chunk of the (variant, splice junction) pairs generated from sjQTL_prep.py"""
    parser = argparse.ArgumentParser(description=message)

    parser.add_argument('-s', metavar='/path/to/splice/junction/usage/file', required=True,
        help='Path to the file generated by make_splice_junction_usage_matrix.proportions.py')
    parser.add_argument('-m', metavar='/path/to/mutations/file', required=True,
        help='Path to file generated by get_variant_matrix_QTL.py')
    parser.add_argument('-pcs', metavar='/path/to/plink2/pca/file', required=True,
        help='File with top genetic PCs generated by plink2 to use a covariates')
    parser.add_argument('-ped', metavar='/path/to/ped/file', required=True,
        help='PED file with sex of individuals to use as a covariate')
    parser.add_argument('-c', metavar='/path/to/chunk/file', required=True,
        help='Chunk file containing (variant, splice junction) pairs to process')
    parser.add_argument('-o', metavar='/path/to/output/file', required=True,
        help='Path to the output file')
    parser.add_argument('--min_minor_allele_frequency', metavar='MIN_MAF', default=0.05, type=check_0_to_1_input(float),
        help='Minimum minor allele frequency to use for sjQTL testing (default: 0.05)')
    parser.add_argument('--min_group_size', metavar='MIN_GROUP_SIZE', default=2, type=check_group_size,
        help='Minimum number of samples (apart from 0) in the 0/0, 0/1, and 1/1 groups for a variant (default: 2)')
    parser.add_argument('--min_mean_usage', metavar='MIN_MEAN_USAGE', default=0.05, type=check_0_to_1_input(float),
        help='Minimum mean splice junction usage (default: 0.05)')
    parser.add_argument('--max_mean_usage', metavar='MAX_MEAN_USAGE', default=0.95, type=check_0_to_1_input(float),
        help='Maximum mean splice junction usage (default: 0.95)')
    parser.add_argument('--usage_range_threshold', metavar='USAGE_RANGE_THRESHOLD', default=0.05, type=check_0_to_1_input(float),
        help='Minimum range of splice junction usage (default: 0.05)')
    parser.add_argument('--threads', metavar='N_THREADS', default=4, type=check_group_size,
        help='Number of cores to use (default: 4)')

    # Parse command-line arguments
    args = parser.parse_args()

    splice_junction_usage_file = args.s
    mutation_file = args.m
    variants_to_sjs_file = args.c
    pcs_file = args.pcs
    ped_file = args.ped
    outfile = args.o

    global MIN_GROUP_SIZE
    global MIN_MEAN_USAGE
    global MAX_MEAN_USAGE
    global USAGE_RANGE_THRESHOLD

    MIN_MAF = args.min_minor_allele_frequency
    MIN_GROUP_SIZE = args.min_group_size
    MIN_MEAN_USAGE = args.min_mean_usage
    MAX_MEAN_USAGE = args.max_mean_usage
    USAGE_RANGE_THRESHOLD = args.usage_range_threshold
    N_THREADS = args.threads

    # Print out parameters
    print(f"Minimum minor allele frequency: {MIN_MAF}")
    print(f"Minimum group size: {MIN_GROUP_SIZE}")
    print(f"Minimum mean splice junction usage: {MIN_MEAN_USAGE}")
    print(f"Maximum mean splice junction usage: {MAX_MEAN_USAGE}")
    print(f"Minimum usage range: {USAGE_RANGE_THRESHOLD}")
    print(f"Number of threads: {N_THREADS}")

    # Read in list of associations to perform sjQTL analysis on
    print("Reading in variant to splice junction mapping file...")
    # Dict mapping variant to splice junctions to test
    variant_to_sjs_final = dict()

    # Read in list of associations to perform sjQTL analysis on
    with open(variants_to_sjs_file) as f:
        for line in f:
            tokens = line.strip().split()
            if len(tokens) != 2:
                continue
            variant = tokens[0]
            sjs = tokens[1].split(",")
            variant_to_sjs_final[variant] = sjs

    print("Reading in splice junction usage file...")
    # Read in splice junction usage data
    global shared_splice_junction_usage
    shared_splice_junction_usage = pd.read_csv(
        splice_junction_usage_file,
        sep='\t',
        index_col=0
    )

    print("Reading in mutation dosage file...")
    global shared_mutation_df
    # Read in mutation dosage data
    shared_mutation_df = pd.read_csv(
        mutation_file,
        sep='\t',
        index_col=0
    )

    # Get population size
    population_size = len(shared_mutation_df.columns.tolist())
    print(f"Population size: {population_size}")

    # Initialize MIN_TOTAL_ALLELE_COUNT
    global MIN_TOTAL_ALLELE_COUNT
    MIN_TOTAL_ALLELE_COUNT = population_size * 2 * MIN_MAF
    print(f"Minimum total allele count: {MIN_TOTAL_ALLELE_COUNT}")

    print("Reading in PCA results file...")
    # Read in PCA results file
    global shared_pc_covariates
    shared_pc_covariates = pd.read_csv(
        pcs_file,
        sep='\t',
        index_col=0
    )
    shared_pc_covariates.index = shared_pc_covariates.index.astype(str)

    print("Reading in PED file...")
    # Read in PED file
    global shared_sex_covariates
    shared_sex_covariates = pd.read_csv(ped_file, sep='\t', usecols=['individual_id', 'sex'], index_col=0)
    shared_sex_covariates.index = shared_sex_covariates.index.astype(str)
    shared_sex_covariates = shared_sex_covariates['sex'].rename('Sex')
    shared_sex_covariates = shared_sex_covariates.replace(1, 0).replace(2, 1)

    print("Running sjQTL analysis...")
    # Create list of all variant-sj pairs to process
    pairs_to_process = []
    for variant in variant_to_sjs_final:
        for sj in variant_to_sjs_final[variant]:
            pairs_to_process.append((variant, sj))

    # Calculate chunk size and create chunks
    total_pairs = len(pairs_to_process)
    chunk_size = 100 # Adjust this multiplier as needed
    pair_chunks = list(chunks(pairs_to_process, chunk_size))

    print(f"Processing {total_pairs} pairs in {len(pair_chunks)} chunks using {N_THREADS} cores")
    print(f"Chunk size: {chunk_size} pairs per chunk")

    # Run parallel processing on chunks
    results = []
    with Pool(N_THREADS) as pool:
        for chunk_results in tqdm(
            pool.imap_unordered(process_chunk, pair_chunks),
            total=len(pair_chunks)
        ):
            results.extend(chunk_results)

    # Create dataframe from results list
    print("Creating results dataframe...")
    results_proportion_df = pd.DataFrame(results)

    print("Sorting results...")
    if not results_proportion_df.empty:
        results_proportion_df = results_proportion_df.sort_values(by=['Normalized P Value'])

    print("Saving output file...")
    results_proportion_df.to_csv(outfile, sep='\t', index=False)


if __name__ == '__main__':
    main()
