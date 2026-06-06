# Load required packages
import argparse
import collections
import os
import pandas as pd
import pysam
import re
import numpy as np
import sys
from ncls import NCLS
from tqdm import *

# These next two lines define the three canonical splice donor/acceptor pairs for
# the plus and minus strand that will be used to determine the strand of a splice junction
PLUS_STRAND_SPLICING_PAIRS = set([('GT', 'AG'), ('GC', 'AG'), ('AT', 'AC')])
MINUS_STRAND_SPLICING_PAIRS = set([('CT', 'AC'), ('CT', 'GC'), ('GT', 'AT')])

# These next three lines define the characters used to represent the strand of a splice junction/read
PLUS_STRAND = '+'
MINUS_STRAND = '-'
INDETERMINANT_STRAND = '?'


# Extracts coordinates of all splice junctions contained in a CIGAR string
def extractSpliceJunctions(cigar, start, chrom):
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


# Ensure that the inputs provided are nonnegative
def nonnegative(numeric_type):
    def require_positive(value):
        try:
            number = numeric_type(value)
        except:
            raise argparse.ArgumentTypeError(f"Input {value} must be a nonnegative number.")

        if number < 0:
            raise argparse.ArgumentTypeError(f"Number {value} must be nonnegative.")
        return number
    return require_positive


# Ensure that the inputs provided are either "HAP1" or "HAP2"
def verify_haplotype(str_type):
    if str_type not in set(['HAP1', 'HAP2']):
        raise argparse.ArgumentTypeError(f'Argument must either be "HAP1" or "HAP2".')
    else:
        return str_type


# Function to infer the strand of a splice junction given its start and end coordinates and
# a pysam object of the human genome fasta. Tries to infer the strand based on the splice sites
# sequences at each end of the splice juction
def infer_sj_strand(chrom, start, end, fasta):
    # Get the leftmost two bases of the splice junction, representing a splice site
    left_splice_site = fasta.fetch(chrom, start - 1, start + 1)

    # Get the rightmost two bases of the splice junction, representing a splice site
    right_splice_site = fasta.fetch(chrom, end - 2, end)

    # Check to see if we can determine what strand this splice site is, either +, -, or ? (which means indeterminate)
    # using the pair of splice sites they contain
    splice_site_pair = (left_splice_site, right_splice_site)
    if splice_site_pair in PLUS_STRAND_SPLICING_PAIRS:
        return PLUS_STRAND
    elif splice_site_pair in MINUS_STRAND_SPLICING_PAIRS:
        return MINUS_STRAND
    else:
        return INDETERMINANT_STRAND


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


def main():
    message = """Gets the distance from allele-specific splice junction to the variants that were used to discover that allele-specific junction"""
    parser = argparse.ArgumentParser(description=message)

    # Add arguments to parser
    parser.add_argument('-s', metavar='Sample name', required=True,
        help="Sample to process (must be same as the sample's name in the file provided to -as_sj_results)")
    parser.add_argument('-b', metavar='/path/to/lrRNA/bam/file', required=True,
        help='Phased BAM file containing all sample read alignments')
    parser.add_argument('-haplotype', metavar='Haplotype BAM file is for', required=True,
        help='The haplotype that the bam is for (either HAP1 or HAP2)')
    parser.add_argument('-as_sj_results', metavar='/path/to/allele/specific/splicing/analysis/file', required=True,
        help='Output file generated by postprocess_as_sj_usage_results.phased.py')
    parser.add_argument('-het_variants', metavar='/path/to/sample/het/variants/file', required=True,
        help='List of all heterozygous variants for the sample, output by get_variants_for_AS_analysis.phased.py')
    parser.add_argument('-f', metavar='/path/to/human/genome/reference/FASTA', required=True,
        help='Human genome reference FASTA file')
    parser.add_argument('-m', required=True, type=nonnegative(int),
        help='Minimum MAPQ score for read alignments')
    parser.add_argument('-o', metavar='/path/to/output/file', required=True,
        help='File to write results to')

    # Parse command-line arguments
    args = parser.parse_args()
    sample = int(args.s)
    bam = args.b
    haplotype = args.haplotype
    # Check haplotype argument
    verify_haplotype(haplotype)
    as_sj_results_file = args.as_sj_results
    variants_file = args.het_variants
    fasta_file = args.f
    MIN_MAPQ = args.m
    outfile = args.o

    # Print options
    print(f'MINIMUM MAPQ: {MIN_MAPQ}')

    # Read in input files
    print(f'Reading in {as_sj_results_file}...')
    as_sj_results_df = pd.read_csv(as_sj_results_file, sep='\t')

    # Filter allele-specific splice junction results to only those for the input sample
    as_sj_results_df = as_sj_results_df.loc[as_sj_results_df['Sample'] == sample]

    # Read in variants file and create an efficient lookup data structure to search them (NCLS lookup table)
    print("Making NCLS lookup tables for each chromosome...")

    # Stores starts of variant per chrom
    chrom_to_variant_starts = collections.defaultdict(list)

    # Stores ends of variant per chrom
    chrom_to_variant_ends = collections.defaultdict(list)

    # Stores IDs of variant per chrom
    chrom_to_IDs = collections.defaultdict(list)

    # Stores variant ID to variant information
    id_to_variant = dict()

    # ID for variant for NCLS lookup table
    id_counter = 0

    # Open variants file
    with open(variants_file) as f:
        # Iterate over each line
        for line in f:
            # Extract information about the variant
            tokens = line.strip().split()
            variant = tokens[0]
            variant_tokens = variant.split(':')
            chrom = variant_tokens[0]
            pos = int(variant_tokens[1])

            # Add variant info to dictionaries that will be used to make the NCLS lookup table
            chrom_to_variant_starts[chrom].append(pos - 1)
            chrom_to_variant_ends[chrom].append(pos)
            chrom_to_IDs[chrom].append(id_counter)

            # Store id to variant mapping
            id_to_variant[id_counter] = variant

            # Increment ID counter
            id_counter += 1

    # Dictionary mapping chromosome to strand to NCLS lookup table
    chrom_to_mutation_lookup = dict()

    # Iterate over all chroms and strands and make the NCLS lookup table for that chromosome and strand and store it in chrom_to_mutation_lookup
    for chrom in chrom_to_variant_starts:
        # Make the starting coordinates for the NCLS lookup table
        starts = chrom_to_variant_starts[chrom]

        # Make the ending coordinates for the NCLS lookup table
        ends = chrom_to_variant_ends[chrom]

        # Make the ids the NCLS lookup table
        ids = chrom_to_IDs[chrom]

        # Make the NCLS lookup table for a chrom and strand
        chrom_to_mutation_lookup[chrom] = NCLS(starts, ends, ids)

    print('Finding SNP distances...')

    # Open up bam file
    bam_file = pysam.AlignmentFile(bam, 'rb')

    # Load the hg38 FASTA file with its index
    fasta = pysam.FastaFile(fasta_file)

    # We only care about the splice junction level, so drop rows that are for the same splice junction
    as_sj_results_df = as_sj_results_df.drop_duplicates(subset=['Splice Junction'])

    # This will hold the read to haplotype to informative SNP distance data
    read_to_haplotype_informative_snp_distances = collections.defaultdict(lambda: collections.defaultdict(dict))

    # Iterate over each row of the preprocessed as_sj_results_df
    for index, row in tqdm(as_sj_results_df.iterrows(), total=as_sj_results_df.shape[0]):
        # Extract relevant splice junction information
        as_sj = row['Splice Junction']
        sj_tokens = as_sj.split('_')
        chrom = sj_tokens[0]
        sj_start = int(sj_tokens[1])
        sj_end = int(sj_tokens[2])
        sj_strand = sj_tokens[3]
    
        # These will store the annotated usage and nonusage counts for the haplotype of interest for the splice junction
        # These will be used as a sanity check to see if the reads we find match with the reads annotated by the results file
        usage_counts = row[f'{haplotype} Usage Counts']
        nonusage_counts  = row[f'{haplotype} Non Usage Counts']
    
        # Running readcounts of the reads we find for this splice junction
        # These will be checked against usage_counts and nonusage_counts for equality
        usage_counts_bam = 0
        nonusage_counts_bam = 0
        
        # Iterate over all reads in the phased bam file that cover the splice junction of interest
        for read in bam_file.fetch(region=f"{chrom}:{sj_start}-{sj_end}"):
            # Boolean to see if the read was successfully assigned to either usage or nonusage read
            assigned = False
    
            # Ignore secondary and supplementary alignments and enforce MAPQ filter
            if not read.is_secondary and not read.is_supplementary and read.mapping_quality >= MIN_MAPQ:
                # Get chrom of read
                chrom_read = read.reference_name
    
                assert chrom == chrom_read
    
                # List that will contain the inferred strand of all splice junctions in this read
                sj_strands = set()
    
                # Pull out splice junctions contained in the read
                sjList = extractSpliceJunctions(read.cigarstring, read.reference_start, chrom)
    
                # Iterate over all discovered splice junctions for this read
                for sj in sjList:
                    # Get the start and end coordinates of the splice junction
                    start = sj[1]
                    end = sj[2]
    
                    # If strand can be successfully inferred, add it to sj_strands
                    strand = infer_sj_strand(chrom, start, end, fasta)
                    if strand != INDETERMINANT_STRAND:
                        sj_strands.add(strand)
    
                # If read has only one possible strand, we can use it in our downstream analysis
                if len(sj_strands) == 1:
                    # Get the strand of the read
                    read_strand = sj_strands.pop()
    
                    # Only process read if its strand agrees with the splice junction of interest's strand
                    if read_strand == sj_strand:
                        # Boolean to signify if the read represents a retained intron for the splice junction of interest
                        intron_retention = False
    
                        # Get exon coordinates of read alignments and populate read_intervals_df_dict with that information
                        mappedBlocks = extractExons(read.cigarstring, read.reference_start, chrom)
    
                        # Iterate over all exons in the read
                        for interval in mappedBlocks:
                            # If the exon spans the entire splice junction, then the read is an intron retention read
                            if interval[0] <= sj_start and interval[1] >= sj_end:
                                # Perform bookeeping
                                nonusage_counts_bam += 1
                                assigned = True
                                intron_retention = True
    
                        # Set of splice junctions that we need to calculate the distance from since they are the splice junctions
                        # that determined whether the read was a usage or nonusage read
                        sjs_to_use = set()
                        
                        # Iterate over all splice junctions again to add them to sj2Count
                        for sj in sjList:
                            if sj[1] == sj_start and sj[2] == sj_end:
                                # If sj is the splice junction of interest, this read is a usage read
                                
                                # Make sure the read has not been assigned yet, otherwise there is a problem
                                assert not assigned
    
                                # Perform bookeeping
                                usage_counts_bam += 1
                                assigned = True
    
                                # Add sj to sjs_to_use
                                sjs_to_use.add((sj[1], sj[2]))
                            elif sj[1] != sj_start and sj[2] == sj_end:                            
                                # If sj only shares the last splice site, this read is a nonusage read
    
                                # Perform bookeeping
                                if not assigned:
                                    nonusage_counts_bam += 1
                                    assigned = True
    
                                # Add sj to sjs_to_use
                                sjs_to_use.add((sj[1], sj[2]))
                            elif sj[1] == sj_start and sj[2] != sj_end:
                                # If sj only shares the first splice site, this read is a nonusage read
    
                                # Perform bookeeping
                                if not assigned:
                                    nonusage_counts_bam += 1
                                    assigned = True
    
                                # Add sj to sjs_to_use
                                sjs_to_use.add((sj[1], sj[2]))
    
                        # Only process read if it was designated as an usage or nonusage read
                        # Other reads are not useful for this analysis
                        if assigned:
                            # Get a hashset of all base pair positions of exons of the read
                            exonic_positions = set()
                            for exon in mappedBlocks:
                                for i in range(exon[0], exon[1] + 1):
                                    exonic_positions.add(i)
    
                            # Stores all distances to haplotype-informative SNPs
                            distances = list()
    
                            # Iterate over all exons in read
                            for interval in mappedBlocks:
                                # Find all SNPS in exons region of read
                                for overlapping_snp in chrom_to_mutation_lookup[chrom_read].find_overlap(interval[0] - 1, interval[1]):
                                    # Convert NCLS 0-based half open coordinates to 1-based closed
                                    snp_start = overlapping_snp[0] + 1
                                    snp_end = overlapping_snp[1]
                                    snp_name = id_to_variant[overlapping_snp[2]]
    
                                    # snp_start should equal snp_end
                                    assert snp_start == snp_end
    
                                    if intron_retention:
                                        # If intron retention read, just calculate distance of snp to start of sj + 1 or end of sj - 1
                                        if snp_start < sj_start:
                                            # snp is before sj_start, so count # bases from from snp to sj_start + 1
                                            exonic_bases = 0
                                            for i in range(snp_start, sj_start + 2):
                                                # Check if i is an exonic position
                                                if i in exonic_positions:
                                                    exonic_bases += 1
                                            distances.append((exonic_bases, snp_name))
                                        elif snp_start > sj_end:
                                            # snp is after sj_end, so count # bases from sj_end - 1 to snp
                                            exonic_bases = 0
                                            for i in range(sj_end - 1, snp_start + 1):
                                                # Check if i is an exonic position
                                                if i in exonic_positions:
                                                    exonic_bases += 1
                                            distances.append((exonic_bases, snp_name))
                                        elif sj_start <= snp_start and snp_start <= sj_end:
                                            # snp is between sj_start and sj_end
                                            # in this case, just need one base to cover both snp and intron retention
                                            distances.append((1, snp_name))
                                        else:
                                            assert False, f'SNP pos {snp_start} needs to occur before, in the middle, or after the splice junction {sj_start}:{sj_end}'
                                    else:
                                        # Calculate distance of exonic SNPs to each splice junction in sjs_to_use
                                        for sj_to_use_start, sj_to_use_end in sjs_to_use:
                                            if snp_start < sj_to_use_start:
                                                # snp is before sj_to_use_start, so count # bases from from snp to sj_to_use_end + 1
                                                exonic_bases = 0
                                                for i in range(snp_start, sj_to_use_end + 2):
                                                    # Check if i is an exonic position
                                                    if i in exonic_positions:
                                                        exonic_bases += 1
                                                distances.append((exonic_bases, snp_name))
                                            elif snp_start > sj_to_use_end:
                                                # snp is after sj_to_use_end, so count # bases from sj_to_use_start - 1 to snp
                                                exonic_bases = 0
                                                for i in range(sj_to_use_start - 1, snp_start + 1):
                                                    # Check if i is an exonic position
                                                    if i in exonic_positions:
                                                        exonic_bases += 1
                                                distances.append((exonic_bases, snp_name))
                                            elif sj_to_use_start <= snp_start and snp_start <= sj_to_use_end:
                                                # snp is between sjs_to_use_start and sjs_to_use_end
                                                # this is invalid
                                                assert False, f'SNP pos {snp_start} cannot be inside the splice junction {sj_start}:{sj_end}'
                                            else:
                                                assert False, f'SNP pos {snp_start} needs to occur before, in the middle, or after the splice junction {sj_start}:{sj_end}'
    
                            if len(distances) == 0:
                                # If no haplotype informative SNP is found, put -1 as the distance
                                read_to_haplotype_informative_snp_distances[as_sj][read.query_name][-1] = -1
                            else:
                                # Otherwise, record the minimum distance SNP to the sj
                                distances = sorted(distances, key = lambda x : x[0])
                                read_to_haplotype_informative_snp_distances[as_sj][read.query_name][distances[0][1]] = distances[0][0]
    
        # Sanity checking
        assert usage_counts_bam == usage_counts
        assert nonusage_counts_bam == nonusage_counts

    print(f'Writing to output file {outfile}...')

    # Create dataframe dictionary of output file
    df_dict = collections.defaultdict(list)
    for sj in read_to_haplotype_informative_snp_distances:
        for read in read_to_haplotype_informative_snp_distances[sj]:
            for snp_name in read_to_haplotype_informative_snp_distances[sj][read]:
                df_dict['Sample'].append(sample)
                df_dict['Splice Junction'].append(sj)
                df_dict['Read'].append(read)
                df_dict['Variant'].append(snp_name)
                df_dict['Distance to haplotype informative SNP'].append(read_to_haplotype_informative_snp_distances[sj][read][snp_name])

    # Convert dict to dataframe
    df = pd.DataFrame.from_dict(df_dict)

    # Write to output file
    df.to_csv(outfile, sep='\t', index=False)

    print('DONE')


if __name__ == '__main__':
    main()
