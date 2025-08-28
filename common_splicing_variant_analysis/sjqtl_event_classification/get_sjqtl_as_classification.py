'''
Author: David Wu (Xing Lab)
Date: 2024.08.07

Given a list of (variant, sj, gene) pairs, find the class of alternative splicing event that
the variant induces in the gene
'''


# Load required packages
import argparse
import collections
import math
import networkx as nx
import numpy as np
import os
import pandas as pd
import statistics
import statsmodels
import statsmodels.api as sm
from networkx import all_simple_paths, get_edge_attributes, MultiDiGraph
from tqdm import *


# Function to extract the metadata from the string representing the metadata from a single file,
def get_metatadata(metadata_string):
    # Dictionary to store metadata key to value mappings
    metadata_dict = dict()

    # Split the metadata strings into discrete key value pairs
    metadata_entries = metadata_string.split(';')

    # Iterate over all key value pairs and parse them and add them to metadata_dict
    for metadata_entry in metadata_entries:
        if metadata_entry != '':
            metadata_entry = metadata_entry.lstrip()
            key_value_pair = metadata_entry.split(' ')
            key = key_value_pair[0]
            value = key_value_pair[1].replace('"', '')
            metadata_dict[key] = value

    return metadata_dict

# Function that, given a list of nodes and edges, builds a splicing graph
def BuildSpliceGraph(nodes, edges):
    spliceGraph = MultiDiGraph()
    spliceGraph.add_nodes_from(nodes)
    edges = [(element[0], element[1], {'edge_type' : element[2]}) for element in edges]
    spliceGraph.add_edges_from(edges)
    return spliceGraph


# Given a transcript structure, add its structure to the nodes and edges list
def get_exon_coordinates(transcript_structure, sj_strand):
    # Get all exon start and ends
    exon_starts = [exon[0] for exon in transcript_structure]
    exon_ends = [exon[1] for exon in transcript_structure]

    # Make sure exon start and ends are in the correct order depending on the strand of the transcript
    if sj_strand == '+':
        exon_starts, exon_ends = sorted(exon_starts), sorted(exon_ends)
    else:
        exon_starts, exon_ends = sorted(exon_ends, reverse=True), sorted(exon_starts, reverse=True)

    return exon_starts, exon_ends


# Add intronic edges of transcript
def add_intronic_edges(exon_starts, exon_ends, edges):
    # Iterate over each consecutive pair of exons to find the introns and add the intron edges to edges
    for exon_index in range(len(exon_starts) - 1):
        # Get intron information
        exon_1_end = exon_ends[exon_index]
        exon_2_start = exon_starts[exon_index + 1]
        edges.add((exon_1_end, exon_2_start, 'intron'))


# Add exonic edge between node_1 and node_2 if the given transcript exons fully enclose the region spanned by node_1 and node_2
def add_exonic_edges(exon_starts, exon_ends, node_1, node_2, edges, strand):
    # Indicator variable tracking whether an exonic edge for this pair of nodes has been added or not
    edge_added = False

    # Iterate over each exon in the transcript
    for exon_index in range(len(exon_starts)):
        # Get exon information
        exon_start = exon_starts[exon_index]
        exon_end = exon_ends[exon_index]

        # If the exon completely covers the region defined by the pair of nodes, then the transcript
        # is exonic in this region, so draw an exon edge between node1 and node2
        if strand == '+':
            if exon_start <= node_1 and exon_end >= node_2:
                assert not edge_added
                edges.add((node_1, node_2, 'exon'))
                edge_added = True
        else:
            if exon_start >= node_1 and exon_end <= node_2:
                assert not edge_added
                edges.add((node_1, node_2, 'exon'))
                edge_added = True


# Function to add all edges to the splice graph
def add_transcript_pair_edges(top_up_transcript_structure_exon_starts, top_up_transcript_structure_exon_ends, top_down_transcript_structure_exon_starts, top_down_transcript_structure_exon_ends, nodes, edges, strand):
    # Iterate over each consecutive pair of nodes in nodes
    for node_index in range(len(nodes) - 1):
        # Get the pair of nodes
        node_1 = nodes[node_index]
        node_2 = nodes[node_index + 1]

        # Add exonic edges
        # Remove the first and last exon as those are not reliably estimated by long read RNA sequencing
        add_exonic_edges(top_up_transcript_structure_exon_starts[1:-1], top_up_transcript_structure_exon_ends[1:-1], node_1, node_2, edges, strand)
        add_exonic_edges(top_down_transcript_structure_exon_starts[1:-1], top_down_transcript_structure_exon_ends[1:-1], node_1, node_2, edges, strand)

    # Add intronic edges
    add_intronic_edges(top_up_transcript_structure_exon_starts, top_up_transcript_structure_exon_ends, edges)
    add_intronic_edges(top_down_transcript_structure_exon_starts, top_down_transcript_structure_exon_ends, edges)


def FindBubbles(spliceGraph):
    '''
    Algorithm:
        * Set 'root' node as current node
        * If the current node has an indegree of two:
            * We have reached the end of a bubble; enumerate all simple paths between the bubble start and bubble end
        * If the current node has outdegree of two:
            * Mark current node as the start of a bubble
            * Pick a child at random and set it to current node
        * Else if current node has outdegree of one:
            * Set child to current node
        * Else:
            * We have reached the root node; terminate procedure
    '''
    # Create an empty list to store all bubbles found in the splice graph
    bubbles = list()

    # Instantiate currentNode and bubbleStart to 'root'
    currentNode, bubbleStart = 'root', 'root'

    # Repeat procedure until bubbleStart is set to 'sink'
    while not bubbleStart == 'sink':
        # Check if currentNode has an indegree of two
        if spliceGraph.in_degree(currentNode) == 2:
            # We have reached the end of a bubble; enumerate all simple paths between bubbleStart and currentNode
            bubbles.append(list(all_simple_paths(spliceGraph, source=bubbleStart, target=currentNode)))
        if spliceGraph.out_degree(currentNode) == 2:
            # We have reached the beginning of a bubble
            bubbleStart = currentNode
            # Select first child of bubbleStart and set it as currentNode
            currentNode = list(spliceGraph.successors(currentNode))[0]
        elif spliceGraph.out_degree(currentNode) == 1:
            # Set child to currentNode
            currentNode = list(spliceGraph.successors(currentNode))[0]
        else:
            # We have reached the root node; set bubbleStart to currentNode, which is 'root'
            bubbleStart = currentNode

    return bubbles


# Given a bubble representing a single AS event between two transcripts, classify the
# AS that is occured to generate that bubble
def ClassifyBubble(bubble, spliceGraph):
    # Extract paths within bubble object
    path1, path2 = bubble

    # Make path1 the longer of the two paths
    if len(path1) < len(path2):
        path1, path2 = path2, path1
    assert len(path1) >= len(path2)

    if len(path1) == 2 and len(path2) == 2:
        # Checks for RI events
        assert path1 == path2
        edges = spliceGraph.get_edge_data(path1[0], path1[-1])
        assert len(edges) == 2
        edge_attributes = [edges[edge]['edge_type'] for edge in edges]
        assert set(edge_attributes) == {'intron', 'exon'}
        return 'RI'
    else:
        # If not RI, then extract the edges of both paths as those will be used for further classification checks
        path1_edges = list()
        for i in range(len(path1) - 1):
            edge_dict = spliceGraph.get_edge_data(path1[i], path1[i + 1])
            assert len(edge_dict.keys()) == 1
            path1_edges.append(edge_dict[0]['edge_type'])

        path2_edges = list()
        for i in range(len(path2) - 1):
            edge_dict = spliceGraph.get_edge_data(path2[i], path2[i + 1])
            assert len(edge_dict.keys()) == 1
            path2_edges.append(edge_dict[0]['edge_type'])

        if len(path1) == 3 and len(path2) == 2:
            # Check for A3SS or A5SS
            assert len(path1_edges) == 2 and len(path2_edges) == 1
            if path1_edges == ['exon', 'intron'] and path2_edges == ['intron']:
                # Check for A5SS or AFE
                assert path1[0] == path2[0]
                return "A5SS"
            elif path1_edges == ['intron', 'exon'] and path2_edges == ['intron']:
                # Check for A3SS or ALE
                assert path1[-1] == path2[-1]
                return "A3SS"
            else:
                assert False
        elif len(path1) == 3 and len(path2) == 3:
            assert len(path1_edges) == 2 and len(path2_edges) == 2
            # Check for AFE and ALE
            if path1[0] == 'root' and path2[0] == 'root':
                if path1_edges == ['root_edge', 'intron'] and path2_edges == ['root_edge', 'intron']:
                    # Check for AFE
                    return 'AFE'
                else:
                    assert False
            elif path1[-1] == 'sink' and path2[-1] == 'sink':
                if path1_edges == ['intron', 'sink_edge'] and path2_edges == ['intron', 'sink_edge']:
                    # Check for ALE
                    return 'ALE'
                else:
                    assert False
            else:
                assert False
        elif len(path1) == 4 and len(path2) == 2:
            assert len(path1_edges) == 3 and len(path2_edges) == 1
            # Check for SE and AFE and ALE
            if path1[0] == 'root' and path2[0] == 'root':
                # Check for AFE
                if path1_edges == ['root_edge', 'intron', 'exon'] and path2_edges == ['root_edge']:
                    return 'AFE'
                else:
                    assert False
            elif path1[-1] == 'sink' and path2[-1] == 'sink':
                if path1_edges == ['exon', 'intron', 'sink_edge'] and path2_edges == ['sink_edge']:
                    # Check for ALE
                    return 'ALE'
                else:
                    assert False
            elif path1_edges == ['intron', 'exon', 'intron'] and path2_edges == ['intron']:
                return "SE"
            else:
                return "COMPLEX"
        elif len(path1) == 4 and len(path2) == 4:
            # Check for MXE
            assert len(path1_edges) == 3 and len(path2_edges) == 3
            if path1_edges == ['intron', 'exon', 'intron'] and path2_edges == ['intron', 'exon', 'intron']:
                return "MXE"
            else:
                return "COMPLEX"
        else:
            # If the bubble can't be classified into one of the simple splicing events, classify it as COMPLEX
            return "COMPLEX"


# Function that takes in a list of leftmost exons, and gets the most common one that is
# also the farthest away from the splice junction boundary
def get_leftmost_exon(left_exons):
    # Count exon occurance
    exon_to_count = collections.defaultdict(int)
    for exon in left_exons:
        exon_to_count[exon] += 1

    exon_counts_list = list()
    for exon in exon_to_count:
        exon_counts_list.append((exon, exon[1], exon_to_count[exon]))

    # Sort the exons by occurance and position and take the most common one that is the
    # furthest away
    exon_counts_list = sorted(exon_counts_list, key = lambda x : (-1 * x[2], x[1]))
    return exon_counts_list[0][0]


# Function that takes in a list of rightmost exons, and gets the most common one that is
# also the farthest away from the splice junction boundary
def get_rightmost_exon(right_exons):
    # Count exon occurance
    exon_to_count = collections.defaultdict(int)
    for exon in right_exons:
        exon_to_count[exon] += 1

    exon_counts_list = list()
    for exon in exon_to_count:
        exon_counts_list.append((exon, exon[1], exon_to_count[exon]))

    # Sort the exons by occurance and position and take the most common one that is the
    # furthest away
    exon_counts_list = sorted(exon_counts_list, key = lambda x : (-1 * x[2], -1 * x[1]))
    return exon_counts_list[0][0]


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


# Ensure that the inputs provided are nonnegative integers
def check_group_size(value):
    ivalue = int(value)
    if ivalue < 1:
        raise argparse.ArgumentTypeError("This argument must be a positive integer value.")
    return ivalue


def main():
    message = """Given a (variant, sj, gene) triples, runs the splicing event type analysis to determine the
                 class of splicing event that ."""
    parser = argparse.ArgumentParser(description=message)

    # Add arguments to parser
    parser.add_argument('-i', metavar='/path/to/input/variant/sj/gene/triples/file', required=True,
        help='Path to the file generated by sjqtl_as_classification_prep.py')
    parser.add_argument('-isoform_quant_file', metavar='/path/to/ESPRESSO/isoform/quantification/file', required=True,
        help='Path to the isoform quantification file generated by ESPRESSO')
    parser.add_argument('-gtf', metavar='/path/to/ESPRESSO/GTF/file', required=True,
        help='Path to the GTF file generated by ESPRESSO')
    parser.add_argument('-m', metavar='/path/to/mutations/file', required=True,
        help='Path to file generated by get_variant_matrix_QTL.py')
    parser.add_argument('-pcs', metavar='/path/to/plink2/pca/file', required=True,
        help='File with top genetic PCs generated by plink2 to use a covariates')
    parser.add_argument('-ped', metavar='/path/to/ped/file', required=True,
        help='PED file with sex of individuals to use as a covariate')
    parser.add_argument('-o', metavar='/path/to/output/file', required=True,
        help='Path to the file to write the splicing event classifications to')
    parser.add_argument('--n_exon_hops', metavar='NUM_EXONS_TO_HOP', default=2, type=check_group_size,
        help='Number of exons to hop to the left and right of a splice junction to define the transcript structure window (default: 2)')
    parser.add_argument('--min_readcount', metavar='MIN_READCOUNT', default=20, type=check_group_size,
        help='Minimum number of reads spanning the transcript region to quantify transcript region usage in a sample (default: 20)')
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
    parser.add_argument('--pval_threshold', metavar='PVAL_THRESHOLD', default=0.05, type=check_0_to_1_input(float),
        help='Maximum P value of an association to consider it valid for classifying splicing event classes (default: 0.05)')

    # Parse command-line arguments
    args = parser.parse_args()

    triples_to_test_file = args.i
    espresso_esp_file = args.isoform_quant_file
    espresso_gtf_file = args.gtf
    mutation_file = args.m
    pcs_file = args.pcs
    ped_file = args.ped
    output_file = args.o

    # Association parameters
    EXON_HOPS = args.n_exon_hops
    MIN_READCOUNT = args.min_readcount
    MIN_MAF = args.min_minor_allele_frequency
    MIN_GROUP_SIZE = args.min_group_size
    MIN_MEAN_USAGE = args.min_mean_usage
    MAX_MEAN_USAGE = args.max_mean_usage
    USAGE_RANGE_THRESHOLD = args.usage_range_threshold
    PVAL_THRESHOLD = args.pval_threshold

    # Print out parameters
    print(f"Number of exon hops: {EXON_HOPS}")
    print(f"Minimum readcount: {MIN_READCOUNT}")
    print(f"Minimum minor allele frequency: {MIN_MAF}")
    print(f"Minimum group size: {MIN_GROUP_SIZE}")
    print(f"Minimum mean splice junction usage: {MIN_MEAN_USAGE}")
    print(f"Maximum mean splice junction usage: {MAX_MEAN_USAGE}")
    print(f"Minimum usage range: {USAGE_RANGE_THRESHOLD}")
    print(f"P value threshold: {PVAL_THRESHOLD}")

    print("Reading in (variant, splice junction, gene) triples file...")
    # Holds all triples to test
    variant_to_sj_to_genes = collections.defaultdict(lambda : collections.defaultdict(set))
    variant_to_sj_to_direction = collections.defaultdict(dict)
    # Read in input triples file
    with open(triples_to_test_file) as f:
        for line in f:
            tokens = line.strip().split()
            variant = tokens[0]
            sj = tokens[1]
            direction = tokens[2]
            gene = tokens[3]
            variant_to_sj_to_genes[variant][sj].add(gene)
            variant_to_sj_to_direction[variant][sj] = direction

    print("Processing ESPRESSO isoform quantification file...")
    # Read in ESPRESSO isoform quantification file
    # We use this file to generate isoform to gene ID mappings
    expresso_data = pd.read_csv(espresso_esp_file, sep='\t', index_col=0)

    # Subset to only isoforms with an annotated gene ID
    expresso_data = expresso_data.dropna(subset=['gene_ID'])
    all_genes = set(expresso_data['gene_ID'])

    # Get gene to transcript and transcript to gene mappings
    gene_to_transcripts = collections.defaultdict(set)
    transcript_to_gene = dict()
    for row in expresso_data.itertuples(index=True):
        index = row[0]
        genes = row[2]
        for gene in genes.split(','):
            gene = gene.split('.')[0]
            gene_to_transcripts[gene].add(index)
            transcript_to_gene[index] = gene

    # Drop metadata columns so that dataframe only includes counts data
    expresso_data.drop(columns=["transcript_name", "gene_ID"], inplace=True)

    print("Processing ESPRESSO GTF file...")
    # Read in the ESPRESSO GTF file to get the transcript to its exons
    transcript_to_exons = collections.defaultdict(set)
    with open(espresso_gtf_file) as f:
        for line in f:
            # Skip header lines
            if line[0] != '#':
                # Parse out metadata and transcript the line represents
                tokens = line.strip().split('\t')
                metadata_dict = get_metatadata(tokens[8])
                transcript_id = metadata_dict['transcript_id']
                if tokens[2] == 'exon':
                    # If line represents an exon entry, parse out the exon information and add it to transcript_to_exons
                    if transcript_id in transcript_to_gene:
                        chrom = tokens[0]
                        start = int(tokens[3])
                        end = int(tokens[4])
                        exon_number = int(metadata_dict['exon_number'])
                        transcript_to_exons[transcript_id].add((chrom, start, end, exon_number))

    # Postprocess the exon to transcript mapping to generate a dictionary mapping a transcript to a sorted
    # list of its transcript in order. Also get the first and last exons for a transcript
    transcript_to_exons_final = dict()
    transcript_to_first_exon = dict()
    transcript_to_last_exon = dict()
    for transcript in transcript_to_exons:
        # Sort list of exons by exon number to make an ordered list
        transcript_to_exons_final[transcript] = sorted(list(transcript_to_exons[transcript]), key=lambda x : x[-1])
        # Get first and last exon of the trancript
        transcript_to_first_exon[transcript] = transcript_to_exons_final[transcript][0]
        transcript_to_last_exon[transcript] = transcript_to_exons_final[transcript][-1]

    print("Reading in mutation dosage file...")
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
    MIN_TOTAL_ALLELE_COUNT = population_size * 2 * MIN_MAF
    print(f"Minimum total allele count: {MIN_TOTAL_ALLELE_COUNT}")

    print("Reading in PCA results file...")
    # Read in PCA results file
    shared_pc_covariates = pd.read_csv(
        pcs_file,
        sep='\t',
        index_col=0
    )
    shared_pc_covariates.index = shared_pc_covariates.index.astype(str)

    print("Reading in PED file...")
    # Read in PED file
    shared_sex_covariates = pd.read_csv(ped_file, sep='\t', usecols=['individual_id', 'sex'], index_col=0)
    shared_sex_covariates.index = shared_sex_covariates.index.astype(str)
    shared_sex_covariates = shared_sex_covariates['sex'].rename('Sex')
    shared_sex_covariates = shared_sex_covariates.replace(1, 0).replace(2, 1)

    # Stores results to write out to output file
    final_results_df_dict = collections.defaultdict(list)

    print("Running association tests to determine the class of splicing event each mutation causes...")
    # Run association tests
    for mutation in tqdm(variant_to_sj_to_genes):
        for sj in variant_to_sj_to_genes[mutation]:
            # Get direction variant changes the splice junction usage
            direction = variant_to_sj_to_direction[mutation][sj]
            for gene in variant_to_sj_to_genes[mutation][sj]:
                # Tracks whether or not we were successful in the association testing to find the splicing event class
                splicing_event_class_determined = False

                # Extract splice junction information
                sj_tokens = sj.split('_')
                sj_start = int(sj_tokens[1])
                sj_end = int(sj_tokens[2])
                sj_strand = sj_tokens[3]

                # Get all transcripts of gene that use the splice junction and store them in transcripts_with_sj
                transcripts_with_sj = set()
                for transcript in gene_to_transcripts[gene]:
                    # Iterate over all transcripts of the gene and get all exons of the transcript
                    exons = transcript_to_exons_final[transcript]

                    # Iterate over all consecutive pairs of exons in the transcript
                    for i in range(len(exons) - 1):
                        # Get the pair of consecutive exons
                        current_exon = exons[i]
                        current_exon_end = current_exon[2]

                        next_exon = exons[i + 1]
                        next_exon_start = next_exon[1]

                        # Check to see if the splice junction in question is splice junction between the
                        # consecutive pair of exons. If so, we have found a transcript that contains the
                        # splice junction in question
                        if current_exon_end + 1 == sj_start and next_exon_start - 1 == sj_end:
                            transcripts_with_sj.add(transcript)
                            break

                # Get the left and rightmost exons EXON_HOPS hops away from the splice junction in all transcripts with the splice junction
                leftmost_exons = list()
                rightmost_exons = list()
                for transcript in transcripts_with_sj:
                    exons = transcript_to_exons_final[transcript]

                    # Get the index of the exon left of the splice junction and
                    # do the same to get the exon to the right of the splice junction
                    left_exon_index = None
                    right_exon_index = None
                    for i in range(len(exons)):
                        # Iterate over all exons of the transcript and see if its borders
                        # match either end of the splice junction. If so, then we have found
                        # an exon bordering the splice junction
                        current_exon = exons[i]
                        current_exon_start = current_exon[1]
                        if current_exon_start - 1 == sj_end:
                            assert right_exon_index is None
                            right_exon_index = i

                        current_exon_end = current_exon[2]
                        if current_exon_end + 1 == sj_start:
                            assert left_exon_index is None
                            left_exon_index = i

                    assert left_exon_index is not None and right_exon_index is not None
                    # Add the exons that are EXON_HOPS hops away from the splice junction, both to the right and left
                    # If the splice junction is less than EXON_HOPS away from the starting or ending exons, add the starting
                    # or ending exons instead
                    leftmost_exons.append(exons[max(left_exon_index - (EXON_HOPS - 1), 0)])
                    rightmost_exons.append(exons[min(right_exon_index + (EXON_HOPS - 1), len(exons) - 1)])

                # Select the most common leftmost and rightmost exons EXON_HOPS away from the splice junction
                # to define the window_start and window_end that will be used to extract the local transcript structure of
                # all the gene's transcripts
                leftmost_exon = get_leftmost_exon(leftmost_exons)
                rightmost_exon = get_rightmost_exon(rightmost_exons)

                # Get the window start and end coordinates
                window_start = leftmost_exon[1]
                window_end = rightmost_exon[2]

                # Get all ESPRESSO transcripts that overlap the transcript structure window
                transcripts_to_use = list()
                for transcript in gene_to_transcripts[gene]:
                    trancript_start = transcript_to_first_exon[transcript][1]
                    transcript_end = transcript_to_last_exon[transcript][2]

                    if trancript_start < window_end and transcript_end > window_start:
                        transcripts_to_use.append(transcript)

                # Truncate each ESPRESSO transcript to only the exons/introns within the window. Also trim off the start and end exons because these are
                # not reliably profiled with nanopore long read RNA sequencing
                transcript_to_exon_structure = dict()
                exon_structure_to_transcripts = collections.defaultdict(set)
                for transcript in transcripts_to_use:
                    exon_structure = list()
                    exons = transcript_to_exons_final[transcript]
                    for exon in exons:
                        exon_start = exon[1]
                        exon_end = exon[2]
                        if exon_start < window_end and exon_end > window_start:
                            if exon == transcript_to_first_exon[transcript]:
                                exon_structure.append((exon_end - 1, exon_end))
                            elif exon == transcript_to_last_exon[transcript]:
                                exon_structure.append((exon_start, exon_start + 1))
                            else:
                                exon_structure.append((max(window_start, exon_start), min(window_end, exon_end)))

                    exon_structure = tuple(exon_structure)
                    transcript_to_exon_structure[transcript] = exon_structure
                    exon_structure_to_transcripts[exon_structure].add(transcript)

                # Give each transcript structure an ID to make things easier to name in later analysis
                exon_structure_to_exon_structure_id = dict()
                exon_structure_id_to_exon_structure = dict()
                counter = 0
                for exon_structure in transcript_to_exon_structure.values():
                    exon_structure_to_exon_structure_id[exon_structure] = counter
                    exon_structure_id_to_exon_structure[counter] = exon_structure
                    counter += 1

                # Create a dataframe of transcript structure usages to use for the linear regression associations
                transcripts_counts_df = expresso_data.loc[transcripts_to_use]
                sample_to_total_counts = transcripts_counts_df.sum()
                df_dict = collections.defaultdict(lambda : collections.defaultdict(int))
                for sample in transcripts_counts_df.columns:
                    sample_counts_series = transcripts_counts_df[sample]
                    for transcript in sample_counts_series.index:
                        exon_structure_id = exon_structure_to_exon_structure_id[transcript_to_exon_structure[transcript]]
                        df_dict[sample][exon_structure_id] += sample_counts_series[transcript]

                df_dict_final = collections.defaultdict(dict)
                for sample in df_dict:
                    if sample_to_total_counts[sample] >= MIN_READCOUNT:
                        for exon_structure_id in df_dict[sample]:
                            df_dict_final[sample][exon_structure_id] = df_dict[sample][exon_structure_id] / sample_to_total_counts[sample]

                proportion_df_ = pd.DataFrame.from_dict(df_dict_final)

                # Get mutation data
                mutation_series = shared_mutation_df.loc[mutation].dropna()

                # Get samples that are shared between proportion_df_ and mutation data
                common_individuals = list(set(mutation_series.index) & set(proportion_df_.columns))

                # Subset mutation data to the common individuals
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

                # Subset proportion usage dataframe to individuals with mutation data
                proportion_df = proportion_df_[individuals_to_use]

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
                    # Stores the result of linear regressions
                    results = list()

                    # Stores whether or not we need to add a dummy left exon to the local transcript structure
                    transcript_structure_id_to_add_left_dummy = dict()

                    # Stores whether or not we need to add a dummy right exon to the local transcript structure
                    transcript_structure_id_to_add_right_dummy = dict()

                    # For each transcript structure previously characterized in the window, attempt to run an association test
                    for transcript_structure_id in proportion_df.index:
                        # The full local transcript structure associated with the transcript_structure_id
                        transcript_structure = exon_structure_id_to_exon_structure[transcript_structure_id]

                        # Boolean to keep track of whether or not we should run a QTL analysis of this local transcript structure
                        should_run_analysis = False

                        # Only try to find out of we need dummy left and right exons if the transcript structure has 1 or more exons in it
                        if len(transcript_structure) > 0:
                            # Get all full-length transcripts that map to this specific local transcript structure
                            all_full_length_transcripts = exon_structure_to_transcripts[transcript_structure]

                            # For each full length transcript, determine whether or not the first and last exon of the full length transcript is also
                            # the first and last exon of the local transcript structure
                            add_left_dummy_booleans = list()
                            add_right_dummy_booleans = list()
                            left_exon_right_coordinate = transcript_structure[0][1]
                            right_exon_left_coordinate = transcript_structure[-1][0]
                            for transcript in all_full_length_transcripts:
                                exons = transcript_to_exons_final[transcript]
                                full_length_left_exon_right_coordinate = exons[0][2]
                                full_length_right_exon_left_coordinate = exons[-1][1]

                                if left_exon_right_coordinate == full_length_left_exon_right_coordinate:
                                    add_left_dummy_booleans.append(False)
                                else:
                                    add_left_dummy_booleans.append(True)

                                if right_exon_left_coordinate == full_length_right_exon_left_coordinate:
                                    add_right_dummy_booleans.append(False)
                                else:
                                    add_right_dummy_booleans.append(True)

                            # Determine if all full length transcripts associated with the local transcript structure agree
                            # in the sense that they either all start wih the leftmost exon in the local transcript structure or dont and
                            # if they all either end with the rightmost exon in the local transcript strcuture or dont
                            # If either condition is not true, then do not try to associate the local transcript structure with the variant
                            # because we will not be able to correctly determine the alternative splicing change of that local transcript structure
                            if len(set(add_left_dummy_booleans)) == 1 and len(set(add_right_dummy_booleans)) == 1:
                                should_run_analysis = True

                                # If all full length transcripts of a local transcript structure agree on the left and right exons
                                # determine whether we need to add a dummy exon to the left and right exons of the local transcript structure
                                # and store that for later use
                                add_left_dummy = add_left_dummy_booleans[0]
                                add_right_dummy = add_right_dummy_booleans[0]

                                assert transcript_structure_id not in transcript_structure_id_to_add_left_dummy
                                assert transcript_structure_id not in transcript_structure_id_to_add_right_dummy

                                transcript_structure_id_to_add_left_dummy[transcript_structure_id] = add_left_dummy
                                transcript_structure_id_to_add_right_dummy[transcript_structure_id] = add_right_dummy
                        else:
                            should_run_analysis = True

                        # Only run QTL analysis if we should
                        if should_run_analysis:
                            # Get the transcript structure usage series
                            proportion_series = proportion_df.loc[transcript_structure_id]
                            assert proportion_series.index.tolist() == mutation_series.index.tolist()

                            # Get usage data
                            usage_list = proportion_series.tolist()

                            # Get mean and range of transcript structure usages
                            mean_usage = statistics.mean(usage_list)
                            usage_range = max(usage_list) - min(usage_list)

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
                                    x = sm.add_constant(predictors)

                                    # Run OLS on unnormalized transcript structure usage data
                                    y = usage_list
                                    unnormalized_lr = sm.OLS(y, x).fit()

                                    if len(unnormalized_lr.params) > 1 and not math.isnan(unnormalized_lr.pvalues['Variant']):
                                        # Make a string representing the transcript structure to save in the dataframe
                                        exon_strings = []
                                        for exon in exon_structure_id_to_exon_structure[transcript_structure_id]:
                                            exon_strings.append(f"{exon[0]}_{exon[1]}")

                                        # Add result fo the results list
                                        results.append({
                                             'Variant': mutation,
                                             'SJ': sj,
                                             'Gene' : gene,
                                             'Transcript Structure ID': transcript_structure_id,
                                             'Transcript Structure' : ','.join(exon_strings),
                                             '# Homozygous Ref': hom_ref_count,
                                             '# Heterozygous': het_count,
                                             '# Homozygous Alt': hom_alt_count,
                                             'Mean Usage' : mean_usage,
                                             'Usage Range' : usage_range,
                                             'Coefficient': unnormalized_lr.params['Variant'],
                                             'Coefficient SE': unnormalized_lr.bse['Variant'],
                                             'P Value': unnormalized_lr.pvalues['Variant']
                                        })

                    # Convert results to a dataframe for easier manipulation
                    results_proportion_df = pd.DataFrame(results)

                    # Make sure we have some results
                    if not results_proportion_df.empty:
                        # Subset results to those passing the p value threshold
                        results_proportion_df = results_proportion_df.loc[results_proportion_df['P Value'] <= PVAL_THRESHOLD].sort_values(by=['P Value'])

                        # Get a list of transcripts that use and don't use the splice junction in question
                        transcript_structure_ids_without_sj = set()
                        transcript_structure_ids_with_sj = set()
                        for transcript_structure_id in exon_structure_id_to_exon_structure:
                            transcript_structure = exon_structure_id_to_exon_structure[transcript_structure_id]
                            contains_sj = False
                            for i in range(len(transcript_structure) - 1):
                                current_exon = transcript_structure[i]
                                sj_curr_start = current_exon[1] + 1

                                next_exon = transcript_structure[i + 1]
                                sj_curr_end = next_exon[0] - 1

                                if sj_curr_start == sj_start and sj_curr_end == sj_end:
                                    contains_sj = True
                                    break

                            if contains_sj:
                                transcript_structure_ids_with_sj.add(transcript_structure_id)
                            else:
                                transcript_structure_ids_without_sj.add(transcript_structure_id)

                        # Get the transcript structures that the variant upregulates
                        up_transcript_structures_df = results_proportion_df.loc[results_proportion_df['Coefficient'] > 0]
                        # Get the transcript structures that the variant upregulates
                        down_transcript_structures_df = results_proportion_df.loc[results_proportion_df['Coefficient'] < 0]

                        # Restrict the candidate up and downregulated local transcript structures to match that of the sjQTL results
                        # For example, if a variant upregulates a splice junction, make sure to only consider local transcript structures
                        # that contain the splice junction for the top upregulated local transcript structure and only consider local transcript
                        # structures that do not contain the splice juctnion for the top downregulated local transcript structure.
                        if direction == '+':
                            all_valid_up_transcript_structure_ids = set(up_transcript_structures_df['Transcript Structure ID']) & transcript_structure_ids_with_sj
                            up_transcript_structures_df = up_transcript_structures_df.loc[up_transcript_structures_df['Transcript Structure ID'].isin(all_valid_up_transcript_structure_ids)]
                            all_valid_down_transcript_structure_ids = set(down_transcript_structures_df['Transcript Structure ID']) & transcript_structure_ids_without_sj
                            down_transcript_structures_df = down_transcript_structures_df.loc[down_transcript_structures_df['Transcript Structure ID'].isin(all_valid_down_transcript_structure_ids)]
                        elif direction == '-':
                            all_valid_down_transcript_structure_ids = set(down_transcript_structures_df['Transcript Structure ID']) & transcript_structure_ids_with_sj
                            down_transcript_structures_df = down_transcript_structures_df.loc[down_transcript_structures_df['Transcript Structure ID'].isin(all_valid_down_transcript_structure_ids)]
                            all_valid_up_transcript_structure_ids = set(up_transcript_structures_df['Transcript Structure ID']) & transcript_structure_ids_without_sj
                            up_transcript_structures_df = up_transcript_structures_df.loc[up_transcript_structures_df['Transcript Structure ID'].isin(all_valid_up_transcript_structure_ids)]
                        else:
                            assert False

                        # Continue only if there is an upregulated and downregulated transcript
                        if not up_transcript_structures_df.empty and not down_transcript_structures_df.empty:
                            # Get the top upregulated and downregulated transcript structure
                            top_up_transcript_structure_id = up_transcript_structures_df.iloc[0]['Transcript Structure ID']
                            top_down_transcript_structure_id = down_transcript_structures_df.iloc[0]['Transcript Structure ID']

                            top_up_transcript_structure = exon_structure_id_to_exon_structure[top_up_transcript_structure_id]
                            top_down_transcript_structure = exon_structure_id_to_exon_structure[top_down_transcript_structure_id]

                            if len(top_up_transcript_structure) == 0:
                                # If either of the transcript structures are empty, classify them as SE if the other transcript has one exon or COMPLEX
                                # if the transcript has more than one exon
                                if len(top_down_transcript_structure) == 1:
                                    as_event = 'SE'
                                else:
                                    as_event = 'COMPLEX'

                                # Set the indicator variable to TRUE
                                splicing_event_class_determined = True
                            elif len(top_down_transcript_structure) == 0:
                                # If either of the transcript structures are empty, classify them as SE if the other transcript has one exon or COMPLEX
                                # if the transcript has more than one exon
                                if len(top_up_transcript_structure) == 1:
                                    as_event = 'SE'
                                else:
                                    as_event = 'COMPLEX'

                                # Set the indicator variable to TRUE
                                splicing_event_class_determined = True
                            else:
                                # Otherwise, make a splicing graph and use it to classify the difference between the two transcripts

                                # Get the booleans representing whether we need to add dummy left and right exons to
                                up_transcript_add_left_dummy = transcript_structure_id_to_add_left_dummy[top_up_transcript_structure_id]
                                up_transcript_add_right_dummy = transcript_structure_id_to_add_right_dummy[top_up_transcript_structure_id]

                                down_transcript_add_left_dummy = transcript_structure_id_to_add_left_dummy[top_down_transcript_structure_id]
                                down_transcript_add_right_dummy = transcript_structure_id_to_add_right_dummy[top_down_transcript_structure_id]

                                # Get the left and right dummy node coordinates representing that a local transcript structure still has exons to the left or right of it in the
                                # full length transcripts
                                dummy_left_node_coordinate_end = min(top_up_transcript_structure[0][0], top_down_transcript_structure[0][0]) - 100
                                dummy_left_node_coordinate_start = dummy_left_node_coordinate_end - 100

                                dummy_right_node_coordinate_start = max(top_up_transcript_structure[-1][1], top_down_transcript_structure[-1][1]) + 100
                                dummy_right_node_coordinate_end = dummy_right_node_coordinate_start + 100

                                # Add left and right dummy nodes if neccessary
                                # Also check if the transcript structure needs final adjusting due to the first/last exon of one being a middle exon in the other to catch AFE/ALE cases
                                top_up_transcript_structure_final = list(top_up_transcript_structure)
                                top_down_transcript_structure_final = list(top_down_transcript_structure)
                                if up_transcript_add_left_dummy:
                                    top_up_transcript_structure_final.append((dummy_left_node_coordinate_start, dummy_left_node_coordinate_end))
                                else:
                                    top_up_transcript_structure_final = sorted(top_up_transcript_structure_final, key=lambda x : x[0])
                                    left_inner = top_up_transcript_structure_final[0][1]
                                    new_exon_end = None
                                    for exon in top_down_transcript_structure_final:
                                        exon_inner = exon[1]
                                        if exon_inner == left_inner:
                                            assert not new_exon_end
                                            new_exon_end = exon[0]
                                    if new_exon_end is not None:
                                        top_up_transcript_structure_final[0] = (new_exon_end, left_inner)

                                if up_transcript_add_right_dummy:
                                    top_up_transcript_structure_final.append((dummy_right_node_coordinate_start, dummy_right_node_coordinate_end))
                                else:
                                    top_up_transcript_structure_final = sorted(top_up_transcript_structure_final, key=lambda x : x[0])
                                    right_inner = top_up_transcript_structure_final[-1][0]
                                    new_exon_end = None
                                    for exon in top_down_transcript_structure_final:
                                        exon_inner = exon[0]
                                        if exon_inner == right_inner:
                                            assert not new_exon_end
                                            new_exon_end = exon[1]
                                    if new_exon_end is not None:
                                        top_up_transcript_structure_final[-1] = (right_inner, new_exon_end)

                                if down_transcript_add_left_dummy:
                                    top_down_transcript_structure_final.append((dummy_left_node_coordinate_start, dummy_left_node_coordinate_end))
                                else:
                                    top_down_transcript_structure_final = sorted(top_down_transcript_structure_final, key=lambda x : x[0])
                                    left_inner = top_down_transcript_structure_final[0][1]
                                    new_exon_end = None
                                    for exon in top_up_transcript_structure_final:
                                        exon_inner = exon[1]
                                        if exon_inner == left_inner:
                                            assert not new_exon_end
                                            new_exon_end = exon[0]
                                    if new_exon_end is not None:
                                        top_down_transcript_structure_final[0] = (new_exon_end, left_inner)

                                if down_transcript_add_right_dummy:
                                    top_down_transcript_structure_final.append((dummy_right_node_coordinate_start, dummy_right_node_coordinate_end))
                                else:
                                    top_down_transcript_structure_final = sorted(top_down_transcript_structure_final, key=lambda x : x[0])
                                    right_inner = top_down_transcript_structure_final[-1][0]
                                    new_exon_end = None
                                    for exon in top_up_transcript_structure_final:
                                        exon_inner = exon[0]
                                        if exon_inner == right_inner:
                                            assert not new_exon_end
                                            new_exon_end = exon[1]
                                    if new_exon_end is not None:
                                        top_down_transcript_structure_final[-1] = (right_inner, new_exon_end)

                                # Get the exon coordiantes (start and end) of all exons in both transcripts
                                top_up_transcript_structure_exon_starts, top_up_transcript_structure_exon_ends = get_exon_coordinates(top_up_transcript_structure_final, sj_strand)
                                top_down_transcript_structure_exon_starts, top_down_transcript_structure_exon_ends = get_exon_coordinates(top_down_transcript_structure_final, sj_strand)

                                # Initialize node lists
                                nodes = set(top_up_transcript_structure_exon_starts[1:] + top_down_transcript_structure_exon_starts[1:] + top_up_transcript_structure_exon_ends[:-1] + top_down_transcript_structure_exon_ends[:-1])
                                auxNodes = [('sink', {'attribute': 'sink'}), ('root', {'attribute': 'root'})]

                                # Initialize edge list
                                edges = {('root', top_up_transcript_structure_exon_ends[0], 'root_edge'), ('root', top_down_transcript_structure_exon_ends[0], 'root_edge'), (top_up_transcript_structure_exon_starts[-1], 'sink', 'sink_edge'), (top_down_transcript_structure_exon_starts[-1], 'sink', 'sink_edge')}

                                # Sort nodes by coordinate
                                if sj_strand == '+':
                                    nodes = sorted(nodes)
                                else:
                                    nodes = sorted(nodes, reverse=True)

                                # Add all exonic and intronic edges to edges
                                add_transcript_pair_edges(top_up_transcript_structure_exon_starts, top_up_transcript_structure_exon_ends, top_down_transcript_structure_exon_starts, top_down_transcript_structure_exon_ends, nodes, edges, sj_strand)

                                # Add auxNodes to nodes
                                nodes += auxNodes

                                # Make the splice graph
                                spliceGraph = BuildSpliceGraph(nodes, edges)

                                # Generate dictionary of attributes associated with each node in spliceGraph
                                edge_attributes = get_edge_attributes(spliceGraph, 'edge_type')

                                # Find all bubbles in spliceGraph
                                bubbles = FindBubbles(spliceGraph)

                                # Initialize a list that will contain all the splicing events associated with the two transcript structures
                                as_events = list()

                                # Iterate over bubbles identified in spliceGraph and add to as_events
                                for bubble in bubbles:
                                    # For each bubble, identify the underlying event
                                    try:
                                        event = ClassifyBubble(bubble, spliceGraph)
                                    except:
                                        assert False, (sj, mutation, gene)
                                    as_events.append(event)

                                # Make the final classification for the (variant, splice junction, gene) triplet
                                if len(as_events) > 1:
                                    as_event = 'COMBINATORIAL'
                                else:
                                    as_event = as_events[0]

                                # Set the indicator variable to TRUE
                                splicing_event_class_determined = True

                # Add results to the final results dataframe dictionary
                final_results_df_dict['Variant'].append(mutation)
                final_results_df_dict['Splice Junction'].append(sj)
                final_results_df_dict['Gene'].append(gene)
                if splicing_event_class_determined:
                    final_results_df_dict['AS Classification'].append(as_event)
                else:
                    final_results_df_dict['AS Classification'].append("Not Classified")

    print("Writing to output file...")
    # Make output dataframe and write it to the output file
    final_results_df = pd.DataFrame.from_dict(final_results_df_dict)
    if not final_results_df.empty:
        final_results_df.to_csv(output_file, sep='\t', index=False)
    print("Done")


if __name__ == '__main__':
    main()
