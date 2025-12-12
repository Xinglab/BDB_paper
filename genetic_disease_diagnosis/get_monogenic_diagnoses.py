'''
Author: David Wu (Xing Lab)
Date: 2025.07.15

This is a script designed to find potential monogenic disease diagnoses caused by splicing mutations in patients with long read RNA sequencing,
trio whole genome sequencing, and phenotype data available.

Our script will produce a tab-separated file with the following pieces of information:
    * Patient
    * Gene
    * Gene's AMELIE Rank
    * Splice Junction
    * Beta binomial alpha
    * Beta binomial beta
    * Direction the patient is an outlier
    * Mean splice junction usage in the population not including the patient
    * Usage of the splice junction in the sample of interest
    * Splice junction counts in the sample
    * Raw p value of the splice junction outlier
    * FDR corrected p value of the splice junction outlier
    * Sex of patient
    * Variant associated with splice junction outlier
    * Number of copies of splicing variant in patient
    * Number of copies of splicing variant in patient's father
    * Number of copies of splicing variant in patient's mother
    * Number of copies of any ClinVar likely pathogenic/pathogenic variants in patient
    * Number of copies of any ClinVar likely pathogenic/pathogenic variants in patient's father
    * Number of copies of any ClinVar likely pathogenic/pathogenic variants in patient's mother
    * Distance of splicing variant to the affected splice junction
    * OMIM monogenic disease ID(s) associated with the gene
    * OMIM monogenic disease name(s) associated with the gene
    * Disease inheritance of OMIM monogenic disease(s)
'''


# Load required packages
import warnings
warnings.simplefilter(action='ignore', category=FutureWarning)

import argparse
import collections
import math
import numpy as np
import os
import pandas as pd
import random
import statistics
import scipy.stats
from scipy import optimize
from statsmodels.stats.multitest import multipletests
from tqdm import *


# Make sure that the output file provided can be written to
def check_output_file_validity(outfile):
    try:
        output = open(outfile, 'w+')
        output.close()
        os.remove(outfile)
    except:
        raise Exception("The output file %s cannot be written to." % outfile)


# Ensure that the inputs provided are positive integers greater than 1
def check_pop_size(value):
    ivalue = int(value)
    if ivalue <= 1:
        raise argparse.ArgumentTypeError("This argument must be a positive integer value greater than 1.")
    return ivalue


# Ensure that the inputs provided are nonnegative integers
def check_mutation_window(value):
    ivalue = int(value)
    if ivalue < 0:
        raise argparse.ArgumentTypeError("This argument must be a nonnegative integer value.")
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


# Function to calculate the negative log likelihood of beta binomial distribution
def loglike_betabinom(params, *args):
    # Get parameters of beta binomial and data
    a, b = params[0], params[1]
    k = args[0]
    n = args[1]

    # Calculate log pmf, or log likelihood, of data
    logpmf = scipy.stats.betabinom.logpmf(k, n, a, b, loc=0)

    # Take the negative sum of the log likelihoods
    return -np.sum(logpmf)


# Function to calculate skew of the dataset
# NOTE: skew is the third central moment / variance**(1.5)
def skew(data):
    data = np.ravel(data)
    mu = data.mean()
    m2 = ((data - mu)**2).mean()
    m3 = ((data - mu)**3).mean()
    return m3 / np.power(m2, 1.5)


# Function to calculate fisher's excess kurtosis of the dataset
# NOTE: Fisher's excess kurtosis is fourth central moment / variance**2 - 3
def kurtosis(data):
    data = np.ravel(data)
    mu = data.mean()
    m2 = ((data - mu)**2).mean()
    m4 = ((data - mu)**4).mean()
    return m4 / m2**2 - 3


# Use method of moments to fit the optimal alpha and beta parameters of the beta distribution
# given the data. This will return the starting values of alpha and beta for use in beta binomial
# distribution fitting
def fitstart(data):
    # Get skewness and kurtosis of data
    g1 = skew(data)
    g2 = kurtosis(data)

    # Calculates the theoretical skewness (sk) and kurtosis (ku) for a beta distribution with the
    # given alpha and beta and returns the differences between theoretical and observed skewness and kurtosis
    def func(x):
        a, b = x
        sk = 2*(b-a)*np.sqrt(a + b + 1) / (a + b + 2) / np.sqrt(a*b)
        ku = a**3 - a**2*(2*b-1) + b**2*(b+1) - 2*a*b*(b+2)
        ku /= a*b*(a+b+2)*(a+b+3)
        ku *= 6
        return [sk-g1, ku-g2]

    # Find the optimal alpha and beta parameters that minimize difference between theoretical and observed skewness and kurtosis
    a, b = optimize.fsolve(func, (1.0, 1.0))
    return a, b


def main():
    message = """Finds potential monogenic disease diagnoses caused by splicing mutations of samples in a population given their long-read RNA seq data,
                 population level long-read RNA seq data, genome sequencing, and phenotype information."""
    parser = argparse.ArgumentParser(description=message)

    # Add arguments to parser
    parser.add_argument('--patients_to_diagnose', metavar='/path/to/patients/file', required=True,
        help='''Path to file that contains patient ids, one per line, of all patients that should be diagnosed''')
    parser.add_argument('--sj_counts', metavar='/path/to/sj/usage/counts', required=True,
        help='''Path of patient splice junction counts tsv file generated by make_splice_junction_usage_matrix.counts.py''')
    parser.add_argument('--sj_to_gene', metavar='/path/to/sj/to/gene/file', required=True,
        help='''Path of splice junction to gene file generated by make_splice_junction_usage_matrix.counts.py''')
    parser.add_argument('--amelie_results_dir', metavar='/path/to/AMELIE/results', required=True,
        help='''Path to the directory containing the AMELIE ranked gene list generated for each patient to be diagnosed.
                These output files are generated by run_amelie.py. Make sure that this directory only contains AMELIE output results
                and not other files.''')
    parser.add_argument('--ped_file', metavar='/path/to/ped/file', required=True,
        help='''Path to PED file containing metadata on the patients to be diagnosed''')
    parser.add_argument('--monogenic_kb', metavar='/path/to/monogenic/disease/knowledgebase', required=True,
        help='''Path to tsv file containing the monogenic disease knowledgebase generated by postprocess_omim_api.py''')
    parser.add_argument('--rare_variants', metavar='/path/to/rare/variants/file', required=True,
        help='''Path to file containing each patient's rare variants generated by get_sample_variant_info.py''')
    parser.add_argument('--pathogenic_variants', metavar='/path/to/pathogenic/variants/file', required=True,
        help='''Path to file containing each patient's OMIM likely pathogenic/pathogenic variants generated by get_sample_variant_info.py''')
    parser.add_argument('--ensembl_to_ncbi_gene', metavar='/path/to/ensembl/ncbi/gene/id/mappings/file', required=True,
        help='''Path to file mapping ensembl gene ids to ncbi gene ids. Can be obtained from the ensembl biomart''')
    parser.add_argument('-o', metavar='/path/to/output/file', required=True,
        help='''Path to write output patient genetic disease diagnoses to''')


    # Optional arguments
    parser.add_argument('--min_usage', metavar='MIN_USAGE', default=0.05, type=check_0_to_1_input(float),
        help='''Minimum usage of either the patient being diagnosed or of the population mean for a splice junction to untergo outlier
                testing (default: 0.05)''')
    parser.add_argument('--max_usage', metavar='MAX_USAGE', default=0.95, type=check_0_to_1_input(float),
        help='''Maximum usage of either the patient being diagnosed or of the population mean for a splice junction to undergo outlier
                testing (default: 0.95)''')
    parser.add_argument('--population_size', metavar='POP_SIZE', default=40, type=check_pop_size,
        help='''Minimum number of patients to use when modeling the distribution of splice junction usage (default: 40)''')
    parser.add_argument('--mutation_window', metavar='MUTATION_WINDOW', default=300, type=check_mutation_window,
        help='''Window (both to the left and right) around each end of the splice junction to use when scanning for splicing variants (default: 300)''')
    parser.add_argument('--readcounts_thresh', metavar='READCOUNTS_THRESHOLD', default=20, type=check_pop_size,
        help='''Minimum number of readcounts to consider a splice junction testable with the outlier test. Specifically, if a splice
                junction in the patient being diagnosed has less than this value of readcounts, the splice junction is not subject to
                outlier test. Also, if the number of individuals in the population used for splice junction usage distribution modeling
                with at least this many counts for a splice junction is less than the --population_size cutoff, the splice junction is not
                subject to outlier testing (default: 20)''')
    parser.add_argument('--usage_difference_thresh', metavar='USAGE_DIFFERENCE_THRESHOLD', default=0.1, type=check_0_to_1_input(float),
        help='''The difference between the patient's splice junction usage and the mean population usage must be this or more in order
                to perform outlier testing for this splice junction in the patient (default: 0.1)''')
    parser.add_argument('--fdr_thresh', metavar='FDR_THRESHOLD', default=0.05, type=check_0_to_1_input(float),
        help='FDR threshold to consider an event as statistically significant (default: 0.05)')
    parser.add_argument('--max_retries', metavar='MAX_RETRIES', default=100, type=check_mutation_window,
        help='''The number of times to retry fitting the beta binomial on the splice junction counts of the population before giving up
                (default: 100)''')

    # Parse command-line arguments
    args = parser.parse_args()

    # Set required arguments
    patients_to_diagnose_file = args.patients_to_diagnose
    sj_usage_counts_file = args.sj_counts
    sj_to_genes_file = args.sj_to_gene
    amelie_results_dir = args.amelie_results_dir
    ped_file = args.ped_file
    monogenic_disease_knowledgebase_file = args.monogenic_kb
    sample_to_variant_info_file = args.rare_variants
    sample_to_pathogenic_variants_file = args.pathogenic_variants
    ensembl_ncbi_gene_id_mapping_file = args.ensembl_to_ncbi_gene
    output_file = args.o

    # Set optional arguments
    MIN_USAGE = args.min_usage
    MAX_USAGE = args.max_usage
    SAMPLE_SIZE_THRESHOLD = args.population_size
    MUTATION_WINDOW = args.mutation_window
    SJ_READCOUNTS_CUTOFF = args.readcounts_thresh
    USAGE_DIFFERENCE_THRESHOLD = args.usage_difference_thresh
    FDR_CUTOFF = args.fdr_thresh
    MAX_RETRIES = args.max_retries

    # Print out all arguments
    print('Argument values used for the analysis:')
    print('------------------------------FILES-------------------------------')
    print(f'Patients to diagnose file: {patients_to_diagnose_file}')
    print(f'Splice junction counts file: {sj_usage_counts_file}')
    print(f'Splice junction to gene file: {sj_to_genes_file}')
    print(f'AMELIE results directory: {amelie_results_dir}')
    print(f'PED file: {ped_file}')
    print(f'Monogenic knowledgebase file: {monogenic_disease_knowledgebase_file}')
    print(f'Rare variants file: {sample_to_variant_info_file}')
    print(f'Pathogenic variants file: {sample_to_pathogenic_variants_file}')
    print(f'Ensembl ID to NCBI gene ID file: {ensembl_ncbi_gene_id_mapping_file}')
    print(f'Output file: {output_file}')
    print('------------------------------------------------------------------')
    print()
    print()
    print('----------------------------PARAMETERS----------------------------')
    print(f'Minimum splice junction usage: {MIN_USAGE}')
    print(f'Maximum splice junction usage: {MAX_USAGE}')
    print(f'Population sample size threshold: {SAMPLE_SIZE_THRESHOLD}')
    print(f'Mutation window: {MUTATION_WINDOW} bp')
    print(f'Splice junction readscounts threshold: {SJ_READCOUNTS_CUTOFF}')
    print(f'Splice junction usage different threshold: {USAGE_DIFFERENCE_THRESHOLD}')
    print(f'FDR threshold: {FDR_CUTOFF}')
    print(f'Maxmium beta binomial distribution fitting tries: {MAX_RETRIES}')
    print('------------------------------------------------------------------')
    print()
    print()

    # Make sure that min usage is less than max usage
    if MIN_USAGE >= MAX_USAGE:
        assert False, "The --min_usage argument must be less than --max_usage argument"

    # Read in the list of patients in diagnose
    print(f"Processing file {patients_to_diagnose_file}...")
    patients_to_diagnose = set()
    with open(patients_to_diagnose_file) as f:
        patients_to_diagnose = [line.strip() for line in f]

    # Read in splice junction usage counts
    print(f"Processing file {sj_usage_counts_file}...")
    splice_junction_usage_counts = pd.read_csv(sj_usage_counts_file, sep='\t', index_col=0)

    # Read in sj to gene pkl file and make a dictionary mapping a gene to all of its detected splice junctions
    print(f"Processing file {sj_to_genes_file}...")
    gene_to_splice_junctions = collections.defaultdict(set)
    splice_junction_usage_sjs = set(splice_junction_usage_counts.index)
    with open(sj_to_genes_file) as f:
        for line in f:
            # Process each line of the file
            tokens = line.strip().split()
            sj = tokens[0]

            # Only consider a splice junction if the splice junction is in the splice junction usage matrix
            if sj in splice_junction_usage_sjs:
                gene = tokens[1]
                gene_to_splice_junctions[gene].add(sj)

    # Read in AMELIE results from the provided directory to make a dict mapping patient to a ranked list of AMELIE genes
    print(f"Processing AMELIE output files in provided directory...")
    patient_to_ranked_amelie_genes = collections.defaultdict(list)
    all_amelie_result_files = [element for element in os.listdir(amelie_results_dir)]
    for all_amelie_result_file in all_amelie_result_files:
        patient = all_amelie_result_file.split('.')[0]

        # Read in AMELIE file for patient and extract its list of genes (genes should be already ranked)
        df = pd.read_csv(f"{amelie_results_dir}/{all_amelie_result_file}", sep='\t')
        patient_to_ranked_amelie_genes[patient] = df['Gene'].tolist()

    print(f"Processing file {ped_file}...")
    # Read in PED file
    sample_metadata_df = pd.read_csv(ped_file, sep='\t')
    sample_metadata_df['individual_id'] = sample_metadata_df['individual_id'].astype(str)
    sample_metadata_df.set_index('individual_id', inplace=True)

    print(f"Processing file {monogenic_disease_knowledgebase_file}...")
    # Read in monogenic disease knowledgebase and store gene to disease/inheritance information in gene_to_omim_disease_and_inheritance
    gene_to_omim_disease_and_inheritance = collections.defaultdict(list)
    monogenic_disease_knowledgebase_df = pd.read_csv(monogenic_disease_knowledgebase_file, sep='\t')
    for index, row in monogenic_disease_knowledgebase_df.iterrows():
        gene = row['Ensembl Gene ID']
        omim_disease_id = row['OMIM Disease ID']
        omim_disease_name = row['OMIM Disease Name']
        inheritance = row['Inheritance']
        gene_to_omim_disease_and_inheritance[gene].append((omim_disease_id, omim_disease_name, inheritance))

    # Read in ncbi to ensenble gene mappings file
    print(f"Processing file {ensembl_ncbi_gene_id_mapping_file}...")
    ncbi_id_to_ensembl_id = collections.defaultdict(set)
    with open(ensembl_ncbi_gene_id_mapping_file) as f:
        f.readline()
        for line in f:
            tokens = line.strip().split()
            if len(tokens) > 1:
                ensembl_id = tokens[0]
                ncbi_id = tokens[1]
                ncbi_id_to_ensembl_id[ncbi_id].add(ensembl_id)

    # Read in patient to pathogenic variants info
    print(f"Processing file {sample_to_pathogenic_variants_file}...")
    patient_to_pathogenic_variants_info = collections.defaultdict(lambda : collections.defaultdict(dict))
    with open(sample_to_pathogenic_variants_file) as f:
        f.readline()
        for line in f:
            tokens = line.rstrip('\n').split('\t')
            patient = tokens[0]
            variant = tokens[1]

            # Get variant copy number information
            patient_copies = tokens[4]
            father_copies = tokens[5]
            mother_copies = tokens[6]

            # Get phase information
            patient_phase = tokens[13]
            if patient_phase != '':
                patient_phase = int(float(patient_phase))
            else:
                patient_phase = '-'

            if patient_copies != '':
                if father_copies != '':
                    father_copies = int(float(father_copies))
                else:
                    father_copies = '-'

                if mother_copies != '':
                    mother_copies = int(float(mother_copies))
                else:
                    mother_copies = '-'

                clinvar_genes = tokens[3]
                for clinvar_gene in clinvar_genes.split('|'):
                    ncbi_gene_id = clinvar_gene.split(':')[1]
                    for ensembl_gene_id in ncbi_id_to_ensembl_id[ncbi_gene_id]:
                        patient_to_pathogenic_variants_info[patient][ensembl_gene_id][variant] = (int(float(patient_copies)), father_copies, mother_copies, patient_phase)

    #assert set(splice_junction_usage_counts.columns) == set(patient_to_ranked_amelie_genes.keys()), "Splice junction usage matrix and AMELIE results do not have the same samples!"

    # Keep track of how many (patient, splice junction) pairs that failed distribution fitting
    fail_counter = 0

    # Run first pass statistical tests to calculate outlier splice junction usage and add results to the dict result_df_list
    print(f"Running splice junction outlier detection analysis...")
    result_df_list = collections.defaultdict(list)
    for patient in tqdm(patients_to_diagnose):
        # Get the AMELIE ranked genes for a patient
        ranked_gene_list = patient_to_ranked_amelie_genes[patient]

        # Iterate over all AMELIE genes and run outlier detection stat tests between splice junctions of these genes for this patient
        for i in range(len(ranked_gene_list)):
            # Get i + 1th ranked gene
            gene = ranked_gene_list[i]

            # Get all splice junctions for the genes and attempt to run outlier detect stat tests for them
            all_gene_splice_junctions = gene_to_splice_junctions[gene]
            for splice_junction in all_gene_splice_junctions:
                # Extract the splice junction usage from splice_junction_usage and turn that row into a dict
                # mapping patients to their usage of the splice junction, while dropping patients with undefined
                # splice junction usages
                splice_junction_counts_dict = splice_junction_usage_counts.loc[splice_junction].dropna().to_dict()

                # Only run a stats test if patient has a defined splice junction usage for this splice junction
                if patient in splice_junction_counts_dict:
                    # Extract the counts data stored in each entry of the series. Namely, the readcounts using
                    # the splice junction and the total readcounts covering that splice junction
                    patient_counts_tokens = splice_junction_counts_dict[patient].split(',')
                    patient_sj_usage_counts = int(patient_counts_tokens[0])
                    patient_total_counts = int(patient_counts_tokens[1])

                    # Only perform outlier testing if the patient has sufficient splice junction counts
                    if patient_total_counts >= SJ_READCOUNTS_CUTOFF:
                        # Calculate splice junction usage
                        patient_usage = patient_sj_usage_counts / patient_total_counts

                        # Stores sj usage counts for patients other than the patient
                        population_sj_usage_counts = list()
                        # Stores total sj counts for patients other than the patient
                        population_total_counts = list()
                        # Stores sj usage for patients other than the patient
                        population_usages = list()
                        # Stores sj usage counts for all patients, including the patient
                        population_usages_outlier_detection = list()

                        # Populate the above four lists
                        for individual in splice_junction_counts_dict:
                            counts_tokens = splice_junction_counts_dict[individual].split(',')
                            sj_counts = int(counts_tokens[0])
                            total_counts = int(counts_tokens[1])

                            # Only add to population_usages_outlier_detection if total counts above threshold
                            if total_counts >= SJ_READCOUNTS_CUTOFF:
                                population_usages_outlier_detection.append((individual, sj_counts / total_counts))

                            if individual != patient:
                                population_sj_usage_counts.append(sj_counts)
                                population_total_counts.append(total_counts)
                                population_usages.append(sj_counts / total_counts)

                        # Only run stats test of we have enough people in the population
                        num_useful_patients = len([element for element in population_total_counts if element >= SJ_READCOUNTS_CUTOFF])
                        if num_useful_patients >= SAMPLE_SIZE_THRESHOLD:
                            # Check if patient has the highest or lowest splice junction usage among all high counts patients
                            sorted_population_usages = sorted(population_usages_outlier_detection, key=lambda x : x[-1])
                            patient_is_outlier = False
                            if patient == sorted_population_usages[0][0]:
                                patient_is_outlier = not math.isclose(sorted_population_usages[0][1], sorted_population_usages[1][1], abs_tol=0.01)
                            elif patient == sorted_population_usages[-1][0]:
                                patient_is_outlier = not math.isclose(sorted_population_usages[-1][1], sorted_population_usages[-2][1], abs_tol=0.01)

                            # Only run outlier detection step if patient in an outlier
                            if patient_is_outlier:
                                # If sj usage counts are all 0, then skip distribution fitting and set the final alpha and beta parameters
                                if set(population_sj_usage_counts) == set([0]):
                                    a, b = 1, 1000
                                    optimization_success = True
                                # If sj usage counts are all 0, then skip distribution fitting and set the final alpha and beta parameters
                                elif set(population_sj_usage_counts) == set([1]):
                                    a, b = 1000, 1
                                    optimization_success = True
                                else:
                                    # Get the alpha and beta start values using the method of moments
                                    a_start, b_start = fitstart(population_usages)

                                    # Try to use negative log likelihood minimization to find the optimal alpha and beta parameters for beta binomial distribution
                                    res = optimize.minimize(loglike_betabinom, x0=[a_start, b_start], args=(population_sj_usage_counts, population_total_counts), method='Nelder-Mead')
                                    optimization_success = res.success

                                    # Retry optimization if first attempt was not successful
                                    if not optimization_success:
                                        res = optimize.minimize(loglike_betabinom, x0=[1, 1000], args=(population_sj_usage_counts, population_total_counts), method='Nelder-Mead')
                                        optimization_success = res.success

                                    # Retry optimization if first attempt was not successful
                                    if not optimization_success:
                                        res = optimize.minimize(loglike_betabinom, x0=[1000, 1], args=(population_sj_usage_counts, population_total_counts), method='Nelder-Mead')
                                        optimization_success = res.success

                                    # Retry optimization if first attempt was not successful
                                    retry_counter = 0
                                    while not optimization_success and retry_counter < MAX_RETRIES:
                                        a_start, b_start = random.uniform(0, 1000), random.uniform(0, 1000)
                                        res = optimize.minimize(loglike_betabinom, x0=[a_start, b_start], args=(population_sj_usage_counts, population_total_counts), method='Nelder-Mead')
                                        optimization_success = res.success
                                        retry_counter += 1

                                    # If beta binomial fitting converged, extract fitted alpha and beta
                                    if optimization_success:
                                        a, b = res.x

                                if optimization_success:
                                    # Calculate p value of the patient's observed readcounts of each side of the fitted beta binomial distribution
                                    cdf = scipy.stats.betabinom.cdf(patient_sj_usage_counts, patient_total_counts, a, b, loc=0)
                                    sf = scipy.stats.betabinom.sf(patient_sj_usage_counts, patient_total_counts, a, b, loc=0)

                                    # Take the minimum p value and multiply by 2 to account for the fact that you are doing a two sided test
                                    pval = min(cdf, sf) * 2

                                    # Get the directionality of the patient's outlier-ness
                                    if cdf <= sf:
                                        direction = 'less'
                                    else:
                                        direction = 'more'

                                    # Get fitting mean population usage
                                    mean_population_usage = scipy.stats.betabinom.mean(patient_total_counts, a, b, loc=0) / patient_total_counts

                                    # Only add result if patient differs from sample mean by at least USAGE_DIFFERENCE_THRESHOLD
                                    if abs(patient_usage - mean_population_usage) >= USAGE_DIFFERENCE_THRESHOLD:
                                        # Only add result if patient or population mean usage is between MIN_USAGE and MAX_USAGE
                                        if (patient_usage >= MIN_USAGE and patient_usage <= MAX_USAGE) or (mean_population_usage >= MIN_USAGE and mean_population_usage <= MAX_USAGE):
                                            # Add the test results and other relevant info to result_df_list
                                            result_df_list['Patient'].append(patient)
                                            result_df_list['Gene'].append(gene)
                                            result_df_list['AMELIE Rank'].append(i + 1)
                                            result_df_list['Splice Junction'].append(splice_junction)
                                            result_df_list['Fit Alpha'].append(round(a, 4))
                                            result_df_list['Fit Beta'].append(round(b, 4))
                                            result_df_list['Outlier Direction'].append(direction)
                                            result_df_list['Mean Population Usage'].append(round(mean_population_usage, 4))
                                            result_df_list['Sample Usage'].append(round(patient_usage, 4))
                                            result_df_list['Sample Counts'].append(f"{patient_sj_usage_counts}/{patient_total_counts}")
                                            result_df_list['p_value'].append(pval)
                                else:
                                    # If fitting fails, increment fitting counter by 1
                                    fail_counter += 1

    print(f"There were {fail_counter} (patient, splice junction) pairs for which fitting of the beta binomial distribution failed")

    # Convert result_df_list to a pandas DataFrame
    result_df = pd.DataFrame.from_dict(result_df_list)

    # Apply FDR correction and sort dataframe by corrected p values
    result_df['p_adj'] = multipletests(result_df['p_value'].tolist(), method='fdr_bh', is_sorted=False, returnsorted=False)[1].tolist()
    result_df = result_df.sort_values(by='p_adj')

    # Take the significant p values
    final_results = result_df.loc[result_df['p_adj'] <= FDR_CUTOFF]

    # Get all genomic coordinates in each patient within MUTATION_WINDOW bp of a outlier splice junction in that patient
    patient_to_coordinate_to_splice_junction = collections.defaultdict(lambda : collections.defaultdict(set))
    for index, row in final_results.iterrows():
        patient = row['Patient']
        gene = row['Gene']
        sj = row['Splice Junction']
        sj_tokens = sj.split('_')
        chrom = sj_tokens[0]
        start = int(sj_tokens[1])
        end = int(sj_tokens[2])

        for i in range(-1 * MUTATION_WINDOW, MUTATION_WINDOW + 1):
            patient_to_coordinate_to_splice_junction[patient][(chrom, start + i)].add(sj)
            patient_to_coordinate_to_splice_junction[patient][(chrom, end + i)].add(sj)

    # Read in patient to rare variants info
    print(f"Processing file {sample_to_variant_info_file}...")
    patient_to_sj_to_variant_info = collections.defaultdict(lambda : collections.defaultdict(set))
    with open(sample_to_variant_info_file) as f:
        f.readline()
        for line in f:
            tokens = line.rstrip('\n').split('\t')
            patient = tokens[0]
            variant = tokens[1]

            # Extract variant info
            variant_tokens = variant.split(':')
            chrom = variant_tokens[0]
            pos = int(variant_tokens[1])
            ref = variant_tokens[2]
            alt = variant_tokens[3]

            # Get positions that the variant affects
            positions = set()
            max_ref_alt_len = max(len(ref), len(alt))
            for i in range(max_ref_alt_len):
                positions.add(pos + i)

            # Associate variants with splice junction outliers in each patient
            for position in positions:
                variant_coordinate = (chrom, position)
                if variant_coordinate in patient_to_coordinate_to_splice_junction[patient]:
                    for sj in patient_to_coordinate_to_splice_junction[patient][variant_coordinate]:
                        patient_copies = tokens[2]
                        father_copies = tokens[3]
                        mother_copies = tokens[4]

                        # Get phase information
                        patient_phase = tokens[11]
                        if patient_phase != '':
                            patient_phase = int(float(patient_phase))
                        else:
                            patient_phase = '-'

                        if patient_copies != '':
                            if father_copies != '':
                                father_copies = int(float(father_copies))
                            else:
                                father_copies = '-'

                            if mother_copies != '':
                                mother_copies = int(float(mother_copies))
                            else:
                                mother_copies = '-'
                            patient_to_sj_to_variant_info[patient][sj].add((variant, int(float(patient_copies)), mother_copies, father_copies, patient_phase))

    print("Finding variants associated with splice junction outliers...")
    # Add splicing variant, pathogenic variant, and sex information to the output dataframe
    # Maps patient to its sex
    patient_to_sex = dict()

    # Stores column information for the final dataframe
    patient_sex_col = list()
    variants_col = list()
    patient_copies_col = list()
    father_copies_col = list()
    mother_copies_col = list()
    patient_phase_col = list()
    pathogenic_variants_col = list()
    pathogenic_variants_patient_copies_col = list()
    pathogenic_variants_father_copies_col = list()
    pathogenic_variants_mother_copies_col = list()
    pathogenic_variants_patient_phase_col = list()

    # Iterate over each row in final_results and
    rows_to_merge = list()
    for index, row in tqdm(final_results.iterrows(), total=final_results.shape[0]):
        patient = row['Patient']
        sj = row['Splice Junction']
        gene = row['Gene']

        # Add relevant information if there are one/more variants associated with the sj outlier
        for variant_entry in patient_to_sj_to_variant_info[patient][sj]:
            if sample_metadata_df.loc[patient]['sex'] == 1:
                patient_sex_col.append("Male")
                patient_to_sex[patient] = "Male"
            elif sample_metadata_df.loc[patient]['sex'] == 2:
                patient_sex_col.append("Female")
                patient_to_sex[patient] = "Female"

            variants_col.append(variant_entry[0])
            patient_copies_col.append(variant_entry[1])
            mother_copies_col.append(variant_entry[2])
            father_copies_col.append(variant_entry[3])
            patient_phase_col.append(variant_entry[4])

            pathogenic_variants = [variant for variant in patient_to_pathogenic_variants_info[patient][gene]]
            pathogenic_variants_info = [patient_to_pathogenic_variants_info[patient][gene][variant] for variant in pathogenic_variants]

            pathogenic_variants_col.append(",".join(pathogenic_variants))
            pathogenic_variants_patient_copies_col.append(",".join([str(info[0]) for info in pathogenic_variants_info]))
            pathogenic_variants_father_copies_col.append(",".join([str(info[1]) for info in pathogenic_variants_info]))
            pathogenic_variants_mother_copies_col.append(",".join([str(info[2]) for info in pathogenic_variants_info]))
            pathogenic_variants_patient_phase_col.append(",".join([str(info[3]) for info in pathogenic_variants_info]))

            rows_to_merge.append(row)

    final_results = pd.concat(rows_to_merge, axis=1).T.reset_index(drop=True)
    final_results['Patient Sex']= patient_sex_col
    final_results['Variant'] = variants_col
    final_results['Patient Copies'] = patient_copies_col
    final_results['Father Copies'] = father_copies_col
    final_results['Mother Copies'] = mother_copies_col
    final_results['Patient Phase'] = patient_phase_col
    final_results['Pathogenic Variant(s)'] = pathogenic_variants_col
    final_results['Pathogenic Variant(s) Patient Copies'] = pathogenic_variants_patient_copies_col
    final_results['Pathogenic Variant(s) Father Copies'] = pathogenic_variants_father_copies_col
    final_results['Pathogenic Variant(s) Mother Copies'] = pathogenic_variants_mother_copies_col
    final_results['Pathogenic Variant(s) Patient Phase'] = pathogenic_variants_patient_phase_col

    final_results.to_csv('dev.csv')

    print("Finding monogenic disease diagnoses...")

    # Create datastructure that contains information about the pathogenic variants in each gene of a patient with a splice junction outlier
    patient_to_gene_to_variant_info = collections.defaultdict(lambda : collections.defaultdict(lambda : collections.defaultdict(dict)))
    for index, row in final_results.iterrows():
        patient = row['Patient']
        gene = row['Gene']
        variant = row['Variant']
        patient_copies = int(row['Patient Copies'])
        
        father_copies = row['Father Copies']
        mother_copies = row['Mother Copies']
        if father_copies != '-':
            father_copies = int(father_copies)

        if mother_copies != '-':
            mother_copies = int(mother_copies)

        phase = row['Patient Phase']
        patient_to_gene_to_variant_info[patient][gene][variant] = (patient_copies, father_copies, mother_copies, phase)
    
    # Find all monogenic disease diagnoses that are consistent with the patient's set of pathogenic variants
    consistent_patient_to_gene_to_diseases = collections.defaultdict(lambda : collections.defaultdict(lambda : collections.defaultdict(set)))
    for patient in patient_to_gene_to_variant_info:
        for gene in patient_to_gene_to_variant_info[patient]:
            # Check to see, for each monogenic disease, if the inheritance pattern matches the variant profile of the patient
            for omim_disease_entry in gene_to_omim_disease_and_inheritance[gene]:
                pathogenic_variant_paternally_inherited = False
                pathogenic_variant_maternally_inherited = False
                pathogenic_variant_denovo = False
            
                variant_phases = set()
                # Determine the inheritance of each pathogenic variant in the patient
                for pathogenic_variant in patient_to_pathogenic_variants_info[patient][gene]:
                    info = patient_to_pathogenic_variants_info[patient][gene][pathogenic_variant]
                    patient_copies = info[0]
                    father_copies = info[1]
                    mother_copies = info[2]
                    phase = info[3]
        
                    if patient_copies == 1:
                        if phase != '-':
                            variant_phases.add(int(phase))

                    if patient_copies > 0 and father_copies == 0 and mother_copies == 0:
                        pathogenic_variant_denovo = True
                    
                    if patient_copies == 1 and father_copies == 1 and mother_copies == 0:
                        pathogenic_variant_paternally_inherited = True
                    elif patient_copies == 1 and father_copies == 0 and mother_copies == 1:
                        pathogenic_variant_maternally_inherited = True
                    elif patient_copies == 2 and father_copies == 1 and mother_copies == 1:
                        pathogenic_variant_maternally_inherited = True
                        pathogenic_variant_paternally_inherited = True
        
                omim_disease_id = str(omim_disease_entry[0])
                omim_disease_name = omim_disease_entry[1]
                inheritance = omim_disease_entry[2]

                if inheritance == 'Autosomal dominant' or inheritance == 'X-linked dominant':
                    for variant in patient_to_gene_to_variant_info[patient][gene]:
                        patient_copies = patient_to_gene_to_variant_info[patient][gene][variant][0]
                        father_copies = patient_to_gene_to_variant_info[patient][gene][variant][1]
                        mother_copies = patient_to_gene_to_variant_info[patient][gene][variant][2]
                        if patient_copies > 0 and (father_copies == '-' or father_copies == 0) and (mother_copies == '-' or mother_copies == 0):
                            consistent_patient_to_gene_to_diseases[patient][gene][omim_disease_id].add((omim_disease_name, inheritance))
                elif inheritance == 'Autosomal recessive':
                    father_passing = pathogenic_variant_paternally_inherited
                    mother_passing = pathogenic_variant_maternally_inherited
                    for variant in patient_to_gene_to_variant_info[patient][gene]:
                        patient_copies = patient_to_gene_to_variant_info[patient][gene][variant][0]
                        father_copies = patient_to_gene_to_variant_info[patient][gene][variant][1]
                        mother_copies = patient_to_gene_to_variant_info[patient][gene][variant][2]

                        if (father_copies == '-' or father_copies < 2) and (mother_copies == '-' or mother_copies < 2):
                            phase = patient_to_gene_to_variant_info[patient][gene][variant][3]
                            if patient_copies == 2:
                                consistent_patient_to_gene_to_diseases[patient][gene][omim_disease_id].add((omim_disease_name, inheritance))
                            elif patient_copies == 1:
                                if phase != '-':
                                    variant_phases.add(int(phase))
                                if father_copies == 1 and mother_copies == 0:
                                    father_passing = True
                                elif mother_copies == 1 and father_copies == 0:
                                    mother_passing = True
                            else:
                                assert False
                    
                    if father_passing and mother_passing:
                        consistent_patient_to_gene_to_diseases[patient][gene][omim_disease_id].add((omim_disease_name, inheritance))
                    elif variant_phases == set([0, 1]):
                        consistent_patient_to_gene_to_diseases[patient][gene][omim_disease_id].add((omim_disease_name, inheritance))

                elif inheritance == 'X-linked recessive':
                    patient_sex = patient_to_sex[patient]
                    girl_mom_passing = pathogenic_variant_maternally_inherited
                    girl_denovo = pathogenic_variant_denovo
                    for variant in patient_to_gene_to_variant_info[patient][gene]:
                        patient_copies = patient_to_gene_to_variant_info[patient][gene][variant][0]
                        father_copies = patient_to_gene_to_variant_info[patient][gene][variant][1]
                        mother_copies = patient_to_gene_to_variant_info[patient][gene][variant][2]

                        if (father_copies == '-' or father_copies == 0) and (mother_copies == '-' or mother_copies < 2):
                            phase = patient_to_gene_to_variant_info[patient][gene][variant][3]
                            if patient_sex == 'Male' and patient_copies > 0:
                                consistent_patient_to_gene_to_diseases[patient][gene][omim_disease_id].add((omim_disease_name, inheritance))
                            elif patient_sex == 'Female' and patient_copies == 2:
                                consistent_patient_to_gene_to_diseases[patient][gene][omim_disease_id].add((omim_disease_name, inheritance))
                            elif patient_sex == 'Female' and patient_copies == 1:
                                if phase != '-':
                                    variant_phases.add(int(phase))
                                if mother_copies == 1 and father_copies == 0:
                                    girl_mom_passing = True
                                elif mother_copies == 0 and father_copies == 0:
                                    girl_denovo = True
                    if girl_mom_passing and girl_denovo:
                        consistent_patient_to_gene_to_diseases[patient][gene][omim_disease_id].add((omim_disease_name, inheritance))
                    elif variant_phases == set([0, 1]):
                        consistent_patient_to_gene_to_diseases[patient][gene][omim_disease_id].add((omim_disease_name, inheritance))
    
    # Add final metadata information
    distance_to_sj = list()
    omim_disease_ids_col = list()
    omim_disease_names_col = list()
    omim_inheritances_col = list()
    rows_to_keep = list()

    # Add monogenic disease diagnoses information
    for index, row in final_results.iterrows():
        patient = row['Patient']
        gene = row['Gene']

        # Add variant to sj distance information
        sj = row['Splice Junction']
        sj_tokens = sj.split('_')
        sj_start = int(sj_tokens[1])
        sj_end = int(sj_tokens[2])
        variant = row['Variant']
        variant_position = int(variant.split(':')[1])
        distance_to_sj.append(min(abs(variant_position - sj_start), abs(variant_position - sj_end)))

        # Will store monogenic diseases that valid diagnoses with the patient's variants
        omim_disease_ids = list()
        omim_disease_names = list()
        omim_inheritances = list()

        # Add monogenic disease information for each disease that is consistent with a patient's variants
        for disease_id in consistent_patient_to_gene_to_diseases[patient][gene]:
            disease_names = list(set([element[0] for element in consistent_patient_to_gene_to_diseases[patient][gene][disease_id]]))
            assert len(disease_names) == 1

            inheritances = list(set([element[1] for element in consistent_patient_to_gene_to_diseases[patient][gene][disease_id]]))
            
            rows_to_keep.append(index)

            omim_disease_ids.append(disease_id)
            omim_disease_names.append(disease_names[0])
            omim_inheritances.append(','.join(inheritances))
            
        # Stringi-fy monogenic diseases so they can be added to the dataframe
        omim_disease_ids_col.append(','.join(omim_disease_ids))
        omim_disease_names_col.append(';'.join(omim_disease_names))
        omim_inheritances_col.append(','.join(omim_inheritances))

    # Add updated column information to the dataframe
    final_results['Variant Distance to Splice Junction'] = distance_to_sj
    final_results['OMIM Disease IDs'] = omim_disease_ids_col
    final_results['OMIM Disease Names'] = omim_disease_names_col
    final_results['OMIM Inheritances'] = omim_inheritances_col

    print("Writing to output...")

    # Subset dataframe to monogenic disease diagnoses only, sort dataframe by AMELIE rank, drop duplicate rows, and filter variants to those that are not homozygous in parents
    final_results = final_results.loc[rows_to_keep].drop_duplicates().sort_values(by=['AMELIE Rank', 'Patient', 'Gene'])
    #final_results = final_results.loc[final_results['Father Copies'] < 2]
    #final_results = final_results.loc[final_results['Mother Copies'] < 2]
    final_results.to_csv(output_file, index=False)

    print("Done")

if __name__ == "__main__":
    main()
