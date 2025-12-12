'''
Author: David Wu and Robert Wang (Xing Lab)
Date: 2025.11.28

This is a script designed to extract splicing information on a list of splice junctions for each read in
a long-read RNA sequencing BAM file. Our script will produce a tab-separated file with the following pieces of information:
    * Read ID (Read for which the row contains information for)
    * Contains Junction or Retained Intron (The type of splicing that the row represents, either the read uses the splice junction or completely retains it)
    * Junction Chromosome
    * Junction Start (1-indexed)
    * Junction End (1-indexed)
    * Junction Strand
'''


# Load required packages
import argparse
import collections
import os
import pandas as pd
import pysam
import re
import numpy as np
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


def main():
    message = """Extracts splice junction usage information associated with each read
        for a given file of long-read RNA sequencing read alignments from a single sample"""
    parser = argparse.ArgumentParser(description=message)

    # Add arguments to parser
    parser.add_argument('-i', metavar='/path/to/input/read/alignments/BAM', required=True,
        help='Path to BAM file of input read alignments from your sample. Make sure your BAM is sorted and indexed.')
    parser.add_argument('-p', metavar='/path/to/population_splice_junctions/tsv', required=True,
        help='Path to output file generated from get_population_splice_junctions.py')
    parser.add_argument('-m', required=True, type=nonnegative(int),
        help='Minimum MAPQ score for read alignments')
    parser.add_argument('-f', metavar='/path/to/genome/fasta', required=True,
        help='Path to hg38 fasta (must be indexed)')
    parser.add_argument('-o', metavar='/path/to/output/file', required=True,
        help='Path to output file. Please ensure this is in the format of {SAMPLE_NAME}.sj.quant.')

    # Parse command-line arguments
    args = parser.parse_args()
    bam_file, pop_sjs_file, MIN_MAPQ, fasta_file, outfile = args.i, args.p, args.m, args.f, args.o

    # Make sure that the output file provided can be written to
    try:
        output = open(outfile, 'w+')
        output.close()
        os.remove(outfile)
    except:
        raise Exception("The output file %s cannot be written to." % outfile)

    # Make sure that the output file name is in the expected format
    assert outfile.endswith('.sj.quant'), "The output filename does not end in '.sj.quant'"
    outfile_prefix = outfile.split('.')[0]
    if '.' in outfile_prefix:
        raise Exception("The output file sample name contains a '.'")

    # Get all population splice junctions in order to quantify retained intron counts for all of them
    # even if the splice junction is not observed in this particular BAM file. Stores the start
    # and end coordinates in two seperated dictionaries that will be used to make the NCLS lookup datastructures
    print("Reading in population splice junction file...")
    all_splice_junctions = set()

    # Stores starts of splice junctions per chrom and strand
    chrom_to_strand_to_splice_junction_starts = collections.defaultdict(lambda : collections.defaultdict(list))

    # Stores ends of splice junctions per chrom and strand
    chrom_to_strand_to_splice_junction_ends = collections.defaultdict(lambda : collections.defaultdict(list))

    # Open file
    with open(pop_sjs_file) as f:
        # Skip header line
        f.readline()

        # Iterate over each line of file
        for line in f:
            # Parse out splice junction info
            tokens = line.strip().split('\t')
            chrom = tokens[0]
            start = int(tokens[1])
            end = int(tokens[2])
            strand = tokens[3]

            # Add splice junction info to appropriate datastructures
            all_splice_junctions.add((chrom, start, end, strand))

            # Note that NCLS lookup table uses 0-indexed half open coordinates while we are using 1-indexed fully closed coordinates
            chrom_to_strand_to_splice_junction_starts[chrom][strand].append(start - 1)
            chrom_to_strand_to_splice_junction_ends[chrom][strand].append(end)

    print("Making NCLS lookup tables for each chromosome...")

    # Dictionary mapping chromosome to strand to NCLS lookup table
    chrom_to_strand_to_splice_junction_lookup = collections.defaultdict(dict)

    # Iterate over all chroms and strands and make the NCLS lookup table for that chromosome and strand and store it in chrom_to_strand_to_splice_junction_lookup
    for chrom in chrom_to_strand_to_splice_junction_starts:
        for strand in chrom_to_strand_to_splice_junction_starts[chrom]:
            # Make the starting coordinates for the NCLS lookup table
            starts = chrom_to_strand_to_splice_junction_starts[chrom][strand]

            # Make the ending coordinates for the NCLS lookup table
            ends = chrom_to_strand_to_splice_junction_ends[chrom][strand]

            # Make the ids the NCLS lookup table (this is not used but required by NCLS)
            ids = [i for i in range(len(chrom_to_strand_to_splice_junction_starts[chrom][strand]))]

            # Make the NCLS lookup table for a chrom and strand
            chrom_to_strand_to_splice_junction_lookup[chrom][strand] = NCLS(starts, ends, ids)

    # Load the hg38 FASTA file with its index
    fasta = pysam.FastaFile(fasta_file)

    print("Processing BAM file...")

    # Read in input bam file as a Pysam object
    samfile = pysam.AlignmentFile(bam_file, 'rb')

    # Open outfile for writing
    output = open(outfile, 'w+')

    # Write header line
    output.write('Read ID\tContains Junction or Retained Intron\tJunction Chrom\tJunction Start\tJunction End\t Junction Strand\n')

    # Initialize read id counter variable
    read_id = 0

    # Iterate over all alignments in samfile
    for read in tqdm(samfile.fetch(), total=samfile.count()):
        # Ignore secondary and supplementary alignments and enforce MAPQ filter
        if not read.is_secondary and not read.is_supplementary and read.mapping_quality >= MIN_MAPQ:
            # Get chrom of read
            chrom = read.reference_name

            # Ensure that the read chromosome is in a chromosome we have splice junction information for
            if chrom in chrom_to_strand_to_splice_junction_lookup:
                # List that will contain the inferred strand of all splice junctions in this read
                sj_strands = set()

                # Pull out splice junctions contained in the read
                sjList = extractsplice_junctions(read.cigarstring, read.reference_start, chrom)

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

                    # Iterate over all splice junctions again to add them to sj2Count
                    for sj in sjList:
                        # Make sure that the splice junction has been seen before
                        assert (chrom, sj[1], sj[2], read_strand) in all_splice_junctions

                        # Write junction in read to output file
                        output.write(f'{read_id}\tContains Junction\t{chrom}\t{sj[1]}\t{sj[2]}\t{read_strand}\n')

                    # Get exon coordinates of read alignments and populate read_intervals_df_dict with that information
                    mappedBlocks = extractExons(read.cigarstring, read.reference_start, chrom)

                    # Iterate over all exons in the read
                    for interval in mappedBlocks:
                        # Only do lookup if strand has a lookup data structure
                        if read_strand in chrom_to_strand_to_splice_junction_lookup[chrom]:
                            # Find any splice junction that overlaps this interval by querying the appropriate NCLS lookup table
                            introns_overlapping = chrom_to_strand_to_splice_junction_lookup[chrom][read_strand].find_overlap(interval[0] - 1, interval[1])

                            # Iterate over all overlapping splice junctions
                            for intron in introns_overlapping:
                                # Pull out splice junction info and convert it to our 1-indexed fully closed coordinates
                                intron_start = intron[0] + 1
                                intron_end = intron[1]

                                # Check if the read exon fully spans the splice junction in question. If so, this read has a retained intron spanning this splice junction
                                if interval[0] <= intron_start and interval[1] >= intron_end:
                                    assert (chrom, intron_start, intron_end, read_strand) in all_splice_junctions

                                    # Write retained intron to output file
                                    output.write(f'{read_id}\tRetained Intron\t{chrom}\t{intron_start}\t{intron_end}\t{read_strand}\n')
        # Increment read_id
        read_id += 1

    # Close output file
    output.close()
    print('Done')


if __name__ == '__main__':
    main()
