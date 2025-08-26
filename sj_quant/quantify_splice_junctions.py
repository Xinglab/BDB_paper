'''
Author: David Wu and Robert Wang (Xing Lab)
Date: 2024.08.07

This is a script designed to extract unique splice junctions and their respective
read counts in a BAM file of long-read RNA sequencing read alignments.
Our script will produce a tab-separated file with the following pieces of information:
    * Chromosome
    * Intron start coordinate (1-indexed)
    * Intron end coordinate (1-indexed)
    * Total number of read alignments supporting the splice junction
    * Total number of read alignments supporting the complete retention of the intron within the splice junction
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
    message = """Extracts and quantifies unique splice junctions associated with a set of input genes
        for a given file of long-read RNA sequencing read alignments from a single sample"""
    parser = argparse.ArgumentParser(description=message)

    # Add arguments to parser
    parser.add_argument('-i', metavar='/path/to/input/read/alignments/BAM', required=True,
        help='Path to BAM file of input read alignments from your sample. Make sure your BAM is sorted.')
    parser.add_argument('-p', metavar='/path/to/population_splice_junctions/tsv', required=True,
        help='Path to file generated from collating the results of get_sample_splice_junctions.py')
    parser.add_argument('-m', required=True, type=nonnegative(int), 
        help='Minimum MAPQ score for read alignments')
    parser.add_argument('-f', metavar='/path/to/genome/fasta', required=True,
        help='Path to hg38 fasta (must be indexed)')
    parser.add_argument('-o', metavar='/path/to/output/file', required=True,
        help='Path to output file. Please ensure this is in the format of {SAMPLE_NAME}.sj.quant. Note that {SAMPLE_NAME} cannot contain a "."')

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

    # Initialize a dictionary object to store mapping information from splice junction to read count
    sj2Count = collections.defaultdict(int)

    # Initialize a dictionary object to store mapping information from splice junction to retained intron read count
    sjRetainedCount = collections.defaultdict(int)

    # Read in input bam file as a Pysam object
    samfile = pysam.AlignmentFile(bam_file, 'rb')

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

                        # Add discovered splice junction to sj2Count
                        sj2Count[(chrom, sj[1], sj[2], read_strand)] += 1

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

                                    # Update sjRetainedCount
                                    sjRetainedCount[(chrom, intron_start, intron_end, read_strand)] += 1   

    print("Writing results to output file...")

    # Construct final output df by filling the dictionary df_dict with data that will converted to the final output df
    df_dict = collections.defaultdict(list)
    for splice_junction in tqdm(all_splice_junctions):
        splice_junction_used_count = sj2Count[splice_junction]
        intron_retention_count = sjRetainedCount[splice_junction]
        if splice_junction_used_count != 0 or intron_retention_count != 0:
            df_dict['Chrom'].append(splice_junction[0])
            df_dict['Start'].append(splice_junction[1])
            df_dict['End'].append(splice_junction[2])
            df_dict['Strand'].append(splice_junction[3])
            df_dict['Read_Counts'].append(splice_junction_used_count)
            df_dict['Retained_Intron_Read_Counts'].append(intron_retention_count)

    # Convert df_dict to pandas dataframe and sort rows of the df by Chrom, Start, and End
    outDF = pd.DataFrame.from_dict(df_dict).sort_values(by=['Chrom', 'Start', 'End', 'Strand'], ascending=True).reset_index(drop=True)

    # Save outDF to outfile
    outDF.to_csv(outfile, sep='\t', index=False)

    print('Done')


if __name__ == '__main__':
    main()
