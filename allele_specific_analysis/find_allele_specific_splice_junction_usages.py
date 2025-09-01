'''
Author: David Wu (Xing Lab)
Date: 2024.08.07

This script finds splice junctions that are differentially used between the two haplotype alleles of a sample
'''


# Load required packages
import argparse
import collections
import numpy as np
import os
import pandas as pd
from functools import partial
from multiprocessing import Pool, cpu_count 
from scipy.stats import contingency, fisher_exact
from tqdm.auto import tqdm


def simulate_fishers_power(prop1, prop2, n1, n2, alpha=0.05, n_simulations=10000):
    """
    Calculate statistical power for Fisher's exact test via simulation.

    Args:
        prop1: Proportion for first group (e.g., HAP1 usage)
        prop2: Proportion for second group (e.g., HAP2 usage)
        n1: Sample size for first group (e.g., HAP1 total counts)
        n2: Sample size for second group (e.g., HAP2 total counts)
        alpha: Significance level
        n_simulations: Number of simulations to run

    Returns:
        float: Estimated statistical power (proportion of significant results)
    """

    # Stores the number of tests where a significant difference was detected
    significant_count = 0

    for _ in range(n_simulations):
        # Simulate counts based on proportions using a binomial distribution
        success1 = np.random.binomial(n1, prop1)
        failure1 = n1 - success1
        success2 = np.random.binomial(n2, prop2)
        failure2 = n2 - success2

        # Create contingency table
        table = np.array([[success1, success2], [failure1, failure2]])

        # Perform Fisher's exact test
        _, p_value = fisher_exact(table)

        # Count significant results
        if p_value < alpha:
            significant_count += 1

    # Calculate power as proportion of significant results
    power = significant_count / n_simulations
    return power


def positive(type_func):
    """Validator for positive numerical arguments."""
    def positive_checker(value):
        ivalue = type_func(value)
        if ivalue <= 0:
            raise argparse.ArgumentTypeError(f"{value} is not a positive {type_func.__name__}")
        return ivalue
    return positive_checker


def check_difference_thresh(type_func):
    """Validator for difference threshold between 0 and 1."""
    def threshold_checker(value):
        ivalue = type_func(value)
        if not 0 <= ivalue <= 1:
            raise argparse.ArgumentTypeError(f"{value} must be between 0 and 1")
        return ivalue
    return threshold_checker


def process_row(row_data, min_counts, usage_diff_thresh, sample, power_min, alpha, n_sims):
    """Process a single row of splice junction data"""

    # Extract input data
    index, row = row_data

    # Initialize datastructure to store results of analysis
    results = collections.defaultdict(list)

    # Check if the HAP1 and HAP2 counts are above min_counts
    if min(row['HAP1 Total Counts'], row['HAP2 Total Counts']) >= min_counts:
        # Extract counts data for this splice junction
        hap1_usage_counts = row['HAP1 Usage Counts']
        hap1_total_counts = row['HAP1 Total Counts']
        hap1_non_usage_counts = hap1_total_counts - hap1_usage_counts

        hap2_usage_counts = row['HAP2 Usage Counts']
        hap2_total_counts = row['HAP2 Total Counts']
        hap2_non_usage_counts = hap2_total_counts - hap2_usage_counts

        # Calculate splice junction usage per haplotype
        hap1_usage = hap1_usage_counts / hap1_total_counts
        hap2_usage = hap2_usage_counts / hap2_total_counts
        abs_usage_diff = abs(hap1_usage - hap2_usage)

        # Make sure that usage of splice junction differs by at least usage_diff_thresh between
        # the two haplotypes
        if abs_usage_diff >= usage_diff_thresh:
            # Calculate the power of fisher's exact test on this set of readcounts
            power = simulate_fishers_power(hap1_usage, hap2_usage,
                                         hap1_total_counts, hap2_total_counts,
                                         alpha=alpha, n_simulations=n_sims)
            
            # Only do a real fisher's exact test on splice junctions that have at least power_min power
            if power >= power_min:
                # Create contingency table of actual observed readcounts
                table = np.array(
                                    [
                                        [hap1_usage_counts, hap2_usage_counts],
                                        [hap1_non_usage_counts, hap2_non_usage_counts]
                                    ]
                                )

                # Perform fisher's exact test
                fisher_exact_result = fisher_exact(table)
                odds_ratio_result = contingency.odds_ratio(table)

                # Return result of statistical testing
                return {
                    'Sample': sample,
                    'Splice Junction': index,
                    'HAP1 Usage Counts': hap1_usage_counts,
                    'HAP1 Non Usage Counts': hap1_non_usage_counts,
                    'HAP2 Usage Counts': hap2_usage_counts,
                    'HAP2 Non Usage Counts': hap2_non_usage_counts,
                    'Absolute Usage Difference': abs_usage_diff,
                    'Odds Ratio (HAP1 : HAP2)': odds_ratio_result.statistic,
                    'p_val': fisher_exact_result.pvalue,
                    'power': power
                }
    # If filters were not passed, return null result indicating that the splice junction was not tested
    return None


def main():
    message = """Given a file with splice junction usage counts per haplotype, perform a fischer's exact test on the 2x2 haplotype by splice junction
                 counts table to see if the splice junction usage is significantly different between haplotypes. Writes the results to the specified output file"""
    parser = argparse.ArgumentParser(description=message)
    
    # Add arguments to parser
    parser.add_argument('-i', metavar='/path/to/splice/junction/usage/file/by/haplotype', required=True,
        help='Path to file generated by quantify_splice_junction_usage_by_haplotype.py')
    parser.add_argument('-s', metavar='sample_name', required=True,
        help='Name of sample from which the -i file was derived from')
    parser.add_argument('-m', default=20, type=positive(int),
        help='Minimum splice junction usage denominator counts for both hap1 and hap2 to perform statistical testing (default: 20)')
    parser.add_argument('--usage_diff_thresh', metavar='USAGE_DIFFERENCE_THRESHOLD', default=0.1, type=check_difference_thresh(float),
        help='Minimum difference in usage between HAP1 and HAP2 to consider for statistical testing (default: 0.1)')
    parser.add_argument('-o', metavar='/path/to/output/tsv', required=True,
        help='Path to output tsv file')
    parser.add_argument('-n_cpus', metavar='num_processes', type=positive(int), default=cpu_count(),
        help='Number of processes to use for parallel processing (default: number of CPU cores)')
    parser.add_argument('--chunk_size', type=positive(int), default=100,
        help='Number of rows to process per chunk (default: 100)')
    parser.add_argument('--power', metavar='BETA', default=0.5, type=check_difference_thresh(float),
        help='Power threshold for performing fishers exact test (default: 0.5)')
    parser.add_argument('--alpha', metavar='ALPHA', default=0.05, type=check_difference_thresh(float),
        help='Alpha to use for power calculation (default: 0.05)')
    parser.add_argument('--n_simulations', type=positive(int), default=10000,
        help='Number of simulations for power calculation (default: 10000)')

    # Parse command-line arguments
    args = parser.parse_args()
    input_file, sample, min_counts, usage_diff_thresh, outfile, num_processes, chunk_size, power_thresh, alpha, n_simulations = (
        args.i, args.s, args.m, args.usage_diff_thresh, args.o, args.n_cpus, args.chunk_size, args.power, args.alpha, args.n_simulations
    )

    if not outfile.endswith('.as.events'):
        assert False, "Output file name must end in '.as.events'"

    # Print parameters
    print(f"Minimum splice junction denominator counts: {min_counts}")
    print(f"Using {num_processes} processes for parallel computation")
    print(f"Processing in chunks of {chunk_size} rows")
    print(f"Power threshold: {power_thresh}")
    print(f"Alpha for power calculations: {alpha}")
    print(f"Running {args.n_simulations} simulations per power calculation")
    print("Running statistical tests...")

    # Read input data
    haplotype_sj_counts_df = pd.read_csv(input_file, sep='\t', index_col=0)
    total_rows = len(haplotype_sj_counts_df)
    print(f"Total rows to process: {total_rows}")

    # Prepare data for parallel processing
    row_data = list(haplotype_sj_counts_df.iterrows())

    # Create partial function with fixed arguments for parallel processing
    process_row_partial = partial(
                                    process_row,
                                    min_counts=min_counts,
                                    usage_diff_thresh=usage_diff_thresh,
                                    sample=sample,
                                    power_min=power_thresh,
                                    alpha=alpha,
                                    n_sims=n_simulations
                                )

    # Process rows of input dataframe in parallel with progress bar
    print(f"\nStarting parallel processing using {num_processes} processes...")
    results = []
    with Pool(processes=num_processes) as pool:
        with tqdm(total=total_rows,
                 desc="Processing rows",
                 unit="rows",
                 bar_format='{l_bar}{bar}| {n_fmt}/{total_fmt} rows [{elapsed}<{remaining}, {rate_fmt}]') as pbar:
            for result in pool.imap_unordered(process_row_partial, row_data, chunksize=chunk_size):
                if result is not None:
                    results.append(result)
                pbar.update()

    print(f"\nProcessed {total_rows} rows")

    # Convert results to DataFrame and write it to the output file specified
    if results:
        results_df = pd.DataFrame(results)
        print("\nWriting results to output file...")
        results_df.to_csv(outfile, sep='\t', index=False)
        print(f"Results written to: {os.path.abspath(outfile)}")
    else:
        print(f"No results")

    print("\nDone!")

if __name__ == "__main__":
    main()
