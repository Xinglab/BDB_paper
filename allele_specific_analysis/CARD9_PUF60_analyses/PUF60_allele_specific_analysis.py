'''
Author: David Wu (Xing Lab)
Date: 2024.08.07

This script quantifies the read level usage of PUF60 splicing events between two haplotypes of the same sample
and tests if there is a difference in usage between the two haplotypes.

'''


# Load required packages
import argparse
import pysam
import re
import numpy as np
from scipy.stats import contingency, fisher_exact
from tqdm import *


# Chromosome of PUF60
chrom_of_interest = 'chr8' 


# Extracts coordinates of all splice junctions contained in a CIGAR string
def extractsplice_junctions(cigar, start, chrom):
    # Parse CIGAR string into blocks of alignment characters
    blocks = re.findall('(\d+)(\D+)', cigar)
    cumlen = np.cumsum([0] + [int(item[0]) if item[1] in {'M', 'D', 'N'} else 0 for item in blocks][:-1])
    blocks = [(cumlen[i]+start, int(blocks[i][0]), blocks[i][1]) for i in range(len(blocks))]

    # Extract splice junction coordinates contained in blocks
    sjIdx = [i for i in range(len(blocks)) if blocks[i][2] == 'N']
    if len(sjIdx) > 0:
        return [(chrom, blocks[idx][0]+1, blocks[idx+1][0]) for idx in sjIdx]
    else:
        return []


# Extracts coordinates of all exons contained in a CIGAR string
def extractExons(cigar, start, chrom):
    # Parse CIGAR string into blocks of alignment characters
    blocks = re.findall('(\d+)(\D+)', cigar)
    cumlen = np.cumsum([0] + [int(item[0]) if item[1] in {'M', 'D', 'N'} else 0 for item in blocks][:-1])
    blocks = [(cumlen[i]+start, int(blocks[i][0]), blocks[i][1]) for i in range(len(blocks))]

    # Find all blocks that are not gaps in the alignment, which represents exons of the read
    newBlocks = [element for element in blocks if element[-1] in {'M', 'D', 'N'}]
    mappedBlocks = list()
    for i in range(len(newBlocks)):
        currBlock = newBlocks[i]
        if currBlock[2] != 'N':
            if i != len(newBlocks) - 1:
                nextBlock = newBlocks[i + 1]
                mappedBlocks.append([int(currBlock[0] + 1), int(nextBlock[0])])
            else:
                mappedBlocks.append([int(currBlock[0] + 1), int(currBlock[0] + currBlock[1])])
    
    # Merge blocks into single combined intervals
    mappedBlocks = merge(mappedBlocks)
    return mappedBlocks


# Merge a list of intervals
def merge(intervals):
    # Sort intervals by start position
    intervals.sort(key=lambda x: x[0])

    # Initialize list that will contained merged intervals
    merged = [intervals[0]]
    for interval in intervals[1:]:
        # Create new interval if the previous and current interval do not overlap, otherwise merge them
        if merged[-1][1] < interval[0] - 1:
            merged.append(interval)
        else:
            merged[-1][1] = max(merged[-1][1], interval[1])
    return merged


# Get intron 6 retention usage and non usage read counts for a haplotype bam file
def get_readcounts_intron_6_retention(bamfile):
    # intron 6 retention coordinates
    exon_start = 143818193
    exon_end   = 143818534

    # Counter variables to keep track of exon usage and non usage read counts
    exon_usage_counts = 0
    total_reads = 0

    # Read in input bam file as a Pysam object
    bam = pysam.AlignmentFile(bamfile, 'rb')

    # Iterate over all alignments in samfile
    for read in tqdm(bam.fetch(), total=bam.count()):
        # Ignore secondary and supplementary alignments and enforce MAPQ filter
        if not read.is_secondary and not read.is_supplementary and read.mapping_quality >= 1:  
            # Get chrom of read
            chrom = read.reference_name
            
            # Check if we are on the right chromosome
            if chrom == chrom_of_interest:
                # Pull out splice junctions contained in the read
                sjList = extractsplice_junctions(read.cigarstring, read.reference_start, chrom)

                if len(sjList) > 0:
                    # Get exon coordinates of read alignments and populate read_intervals_df_dict with that information
                    mappedBlocks = extractExons(read.cigarstring, read.reference_start, chrom)

                    # Get start and end coordinates of read
                    earliest_exon_start = min([element[0] for element in mappedBlocks])
                    latest_exon_end = max([element[1] for element in mappedBlocks])

                    # If read spans the exon of interest
                    if earliest_exon_start <= exon_start and latest_exon_end >= exon_end:
                        # Check of the exons in the read cover the exon of interest
                        contains_exon = False
                        for block in mappedBlocks:
                            if block[0] == exon_start and block[1] == exon_end:
                                contains_exon = True

                        # Increment counters
                        total_reads += 1
                        if contains_exon:
                            exon_usage_counts += 1
    return exon_usage_counts, total_reads


# Get intron 6/7 retention usage and non usage read counts for a haplotype bam file
def get_readcounts_intron_6_7_retention(bamfile):
    # intron 6/7 retention coordinates
    exon_start = 143817862
    exon_end   = 143818534

    # Counter variables to keep track of exon usage and non usage read counts
    exon_usage_counts = 0
    total_reads = 0

    # Read in input bam file as a Pysam object
    bam = pysam.AlignmentFile(bamfile, 'rb')

    # Iterate over all alignments in samfile
    for read in tqdm(bam.fetch(), total=bam.count()):
        # Ignore secondary and supplementary alignments and enforce MAPQ filter
        if not read.is_secondary and not read.is_supplementary and read.mapping_quality >= 1:  
            # Get chrom of read
            chrom = read.reference_name
            
            # Check if we are on the right chromosome
            if chrom == chrom_of_interest:
                # Pull out splice junctions contained in the read
                sjList = extractsplice_junctions(read.cigarstring, read.reference_start, chrom)

                if len(sjList) > 0:
                    # Get exon coordinates of read alignments and populate read_intervals_df_dict with that information
                    mappedBlocks = extractExons(read.cigarstring, read.reference_start, chrom)

                    # Get start and end coordinates of read
                    earliest_exon_start = min([element[0] for element in mappedBlocks])
                    latest_exon_end = max([element[1] for element in mappedBlocks])

                    # If read spans the exon of interest
                    if earliest_exon_start <= exon_start and latest_exon_end >= exon_end:
                        # Check of the exons in the read cover the exon of interest
                        contains_exon = False
                        for block in mappedBlocks:
                            if block[0] == exon_start and block[1] == exon_end:
                                contains_exon = True

                        # Increment counters
                        total_reads += 1
                        if contains_exon:
                            exon_usage_counts += 1
    return exon_usage_counts, total_reads


# Get exon 6 A5SS and exon 7 skipping usage and non usage read counts for a haplotype bam file
def get_readcounts_exon_5_a5ss_exon_7_se(bamfile):
    # exon 6 A5SS and exon 7 skipping coordinates
    exon_start = 143818304
    exon_end   = 143818534

    # Counter variables to keep track of exon usage and non usage read counts
    exon_usage_counts = 0
    total_reads = 0

    # Read in input bam file as a Pysam object
    bam = pysam.AlignmentFile(bamfile, 'rb')

    # Iterate over all alignments in samfile
    for read in tqdm(bam.fetch(), total=bam.count()):
        # Ignore secondary and supplementary alignments and enforce MAPQ filter
        if not read.is_secondary and not read.is_supplementary and read.mapping_quality >= 1:  
            # Get chrom of read
            chrom = read.reference_name
            
            # Check if we are on the right chromosome
            if chrom == chrom_of_interest:
                # Pull out splice junctions contained in the read
                sjList = extractsplice_junctions(read.cigarstring, read.reference_start, chrom)

                if len(sjList) > 0:
                    # Get exon coordinates of read alignments and populate read_intervals_df_dict with that information
                    mappedBlocks = extractExons(read.cigarstring, read.reference_start, chrom)

                    # Get start and end coordinates of read
                    earliest_exon_start = min([element[0] for element in mappedBlocks])
                    latest_exon_end = max([element[1] for element in mappedBlocks])

                    # If read spans the exon of interest
                    if earliest_exon_start <= exon_start and latest_exon_end >= exon_end:
                        # Check of the exons in the read cover the exon of interest
                        contains_exon = False
                        for block in mappedBlocks:
                            if block[0] == exon_start and block[1] == exon_end:
                                contains_exon = True

                        # Increment counters
                        total_reads += 1
                        if contains_exon:
                            exon_usage_counts += 1
    return exon_usage_counts, total_reads


def main():
    message = """Tests the usage of PUF60 splicing events between two haplotypes of a sample"""
    parser = argparse.ArgumentParser(description=message)

    # Add arguments to parser
    parser.add_argument('-hap1_bam', metavar='/path/to/hap1/bam', required=True,
        help='BAM containing haplotype 1 reads from a sample')
    parser.add_argument('-hap2_bam', metavar='/path/to/hap2/bam', required=True,
        help='BAM containing haplotype 2 reads from a sample')

    # Parse command-line arguments
    args = parser.parse_args()

    hap_1_bam = args.hap1_bam
    hap_2_bam = args.hap2_bam

    # Intron 6 retention analysis
    hap_1_exon_usage_counts, hap_1_total_reads = get_readcounts_intron_6_retention(hap_1_bam)
    hap_2_exon_usage_counts, hap_2_total_reads = get_readcounts_intron_6_retention(hap_2_bam)
                    
    hap_1_exon_usage = hap_1_exon_usage_counts / hap_1_total_reads
    hap_2_exon_usage = hap_2_exon_usage_counts / hap_2_total_reads

    hap_1_usage_counts = hap_1_exon_usage_counts
    hap_1_nonusage_counts = hap_1_total_reads - hap_1_exon_usage_counts

    hap_2_usage_counts = hap_2_exon_usage_counts
    hap_2_nonusage_counts = hap_2_total_reads - hap_2_exon_usage_counts

    # Create contingency table
    table = np.array([[hap_1_usage_counts, hap_2_usage_counts], [hap_1_nonusage_counts, hap_2_nonusage_counts]])

    # Perform Fisher's exact test
    _, p_value = fisher_exact(table)

    print('Intron 6 Retention Analysis')

    print(f'HAP1 Intron 6 Retention Reads: {hap_1_exon_usage_counts}')
    print(f'HAP1 Intron 6 Splicing Reads: {hap_1_total_reads - hap_1_exon_usage_counts}')
    print(f'HAP1 Intron 6 Retention Level: {hap_1_exon_usage}')

    print(f'HAP2 Intron 6 Retention Reads: {hap_2_exon_usage_counts}')
    print(f'HAP2 Intron 6 Splicing Reads: {hap_2_total_reads - hap_2_exon_usage_counts}')
    print(f'HAP2 Intron 6 Retention Level: {hap_2_exon_usage}')

    print(f'P Value: {p_value}')

    # Intron 6/7 retention analysis
    hap_1_exon_usage_counts, hap_1_total_reads = get_readcounts_intron_6_7_retention(hap_1_bam)
    hap_2_exon_usage_counts, hap_2_total_reads = get_readcounts_intron_6_7_retention(hap_2_bam)
                    
    hap_1_exon_usage = hap_1_exon_usage_counts / hap_1_total_reads
    hap_2_exon_usage = hap_2_exon_usage_counts / hap_2_total_reads

    hap_1_usage_counts = hap_1_exon_usage_counts
    hap_1_nonusage_counts = hap_1_total_reads - hap_1_exon_usage_counts

    hap_2_usage_counts = hap_2_exon_usage_counts
    hap_2_nonusage_counts = hap_2_total_reads - hap_2_exon_usage_counts

    # Create contingency table
    table = np.array([[hap_1_usage_counts, hap_2_usage_counts], [hap_1_nonusage_counts, hap_2_nonusage_counts]])

    # Perform Fisher's exact test
    _, p_value = fisher_exact(table)

    print('Intron 6/7 Retention Analysis')

    print(f'HAP1 Intron 6/7 Retention Reads: {hap_1_exon_usage_counts}')
    print(f'HAP1 Intron 6/7 Splicing Reads: {hap_1_total_reads - hap_1_exon_usage_counts}')
    print(f'HAP1 Intron 6/7 Retention Level: {hap_1_exon_usage}')

    print(f'HAP2 Intron 6/7 Retention Reads: {hap_2_exon_usage_counts}')
    print(f'HAP2 Intron 6/7 Splicing Reads: {hap_2_total_reads - hap_2_exon_usage_counts}')
    print(f'HAP2 Intron 6/7 Retention Level: {hap_2_exon_usage}')

    print(f'P Value: {p_value}')

    # Exon 6 A5S and Exon 7 Skipping analysis
    hap_1_exon_usage_counts, hap_1_total_reads = get_readcounts_exon_5_a5ss_exon_7_se(hap_1_bam)
    hap_2_exon_usage_counts, hap_2_total_reads = get_readcounts_exon_5_a5ss_exon_7_se(hap_2_bam)
                    
    hap_1_exon_usage = hap_1_exon_usage_counts / hap_1_total_reads
    hap_2_exon_usage = hap_2_exon_usage_counts / hap_2_total_reads

    hap_1_usage_counts = hap_1_exon_usage_counts
    hap_1_nonusage_counts = hap_1_total_reads - hap_1_exon_usage_counts

    hap_2_usage_counts = hap_2_exon_usage_counts
    hap_2_nonusage_counts = hap_2_total_reads - hap_2_exon_usage_counts

    # Create contingency table
    table = np.array([[hap_1_usage_counts, hap_2_usage_counts], [hap_1_nonusage_counts, hap_2_nonusage_counts]])

    # Perform Fisher's exact test
    _, p_value = fisher_exact(table)

    print('Exon 5 A5SS and Exon 7 Skipping Analysis')

    print(f'HAP1 Exon 5 A5SS and Exon 7 Skipping Reads: {hap_1_exon_usage_counts}')
    print(f'HAP1 Other Reads: {hap_1_total_reads - hap_1_exon_usage_counts}')
    print(f'HAP1 Exon 5 A5SS and Exon 7 Skipping Level: {hap_1_exon_usage}')

    print(f'HAP2 Exon 5 A5SS and Exon 7 Skipping Reads: {hap_2_exon_usage_counts}')
    print(f'HAP2 Other Reads: {hap_2_total_reads - hap_2_exon_usage_counts}')
    print(f'HAP2 Exon 5 A5SS and Exon 7 Skipping Level: {hap_2_exon_usage}')

    print(f'P Value: {p_value}')


if __name__ == '__main__':
    main()
