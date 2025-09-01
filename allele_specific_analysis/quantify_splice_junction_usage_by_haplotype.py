'''
Author: David Wu (Xing Lab)
Date: 2024.10.16

This is a script designed to extract unique splice junctions and their respective
read counts in two haplotype BAM files of long-read RNA sequencing read alignments from a single individual.
Our script will produce a tab-separated file with the following pieces of information:
    * Splice Junction ID
    * Total number of read alignments using the splice junction for HAP1
    * Total number of read alignments covering the splice junction for HAP1
    * Total number of read alignments using the splice junction for HAP2
    * Total number of read alignments covering the splice junction for HAP2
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


# Function that, given a bam file (from hap1 or hap2, given by the hap argument), a minimim MAPQ value, a NCLS dictionary, and a set of splice
# junctions, quantifies the usage counts of those splice junctions in reads with MAPQ >= the minimum MAPQ in the bam and stores the splice
# junction usage counts in sj2Count and retained intron counts in sjRetainedCount
def quantify_splice_junctions(bam, fasta, MIN_MAPQ, splice_junctions, chrom_to_strand_to_splice_junction_lookup, sj2Count, sjRetainedCount, hap):
    # Open bam file for reading
    samfile = pysam.AlignmentFile(bam, 'rb')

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

                    # Iterate over all splice junctions again to add them to sj2Count
                    for sj in sjList:
                        # Make sure that the splice junction has been seen before
                        assert (chrom, sj[1], sj[2], read_strand) in splice_junctions

                        # Add discovered splice junction to sj2Count
                        sj2Count[hap][(chrom, sj[1], sj[2], read_strand)] += 1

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
                                    assert (chrom, intron_start, intron_end, read_strand) in splice_junctions

                                    # Update sjRetainedCount
                                    sjRetainedCount[hap][(chrom, intron_start, intron_end, read_strand)] += 1


# Function that, given a bam file (from hap1 or hap2) and a minimim MAPQ value, adds all splice junctions discovered in reads with
# MAPQ >= the minimum MAPQ in the bam to the input set splice_junctions
def discover_splice_junctions(bam, fasta, MIN_MAPQ, splice_junctions):
    # Open bam file for reading
    samfile = pysam.AlignmentFile(bam, 'rb')

    # Iterate over all alignments in samfile
    for read in tqdm(samfile.fetch(), total=samfile.count()):
        # Ignore secondary and supplementary alignments and enforce MAPQ filter
        if not read.is_secondary and not read.is_supplementary and read.mapping_quality >= MIN_MAPQ:
            # Get chrom of read
            chrom = read.reference_name

            # List that will contain the inferred strand of all splice junctions in this read
            sj_strands = set()

            # Pull out splice junctions contained in the read
            sjList = extractSpliceJunctions(read.cigarstring, read.reference_start, chrom)

            # Update sj2Gene and sj2Count with splice junctions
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

                # Add information of all splice junctions in the read to splice_junctions
                for sj in sjList:
                    start = sj[1]
                    end = sj[2]

                    splice_junctions.add((chrom, start, end, read_strand))


def main():
    message = """Extracts and quantifies unique splice junctions associated from hap1 and hap2 reads
        from long-read RNA sequencing read alignments from a single sample"""
    parser = argparse.ArgumentParser(description=message)

    # Add arguments to parser
    parser.add_argument('-hap1', metavar='/path/to/input/read/alignments/HAP1/BAM', required=True,
        help='Path to BAM file of input read alignments from hap1 in a sample')
    parser.add_argument('-hap2', metavar='/path/to/input/read/alignments/HAP2/BAM', required=True,
        help='Path to BAM file of input read alignments from hap2 in a sample (must be from the same sample as that of the bam given to -hap1)')
    parser.add_argument('-m', required=True, type=nonnegative(int),
        help='Minimum MAPQ score for read alignments')
    parser.add_argument('-f', metavar='/path/to/genome/fasta', required=True,
        help='Path to hg38 fasta (must be indexed)')
    parser.add_argument('-o', metavar='/path/to/output/tsv', required=True,
        help='Path to output tsv file containing splice junction quantifications')

    # Parse command-line arguments
    args = parser.parse_args()
    hap1_bam_file, hap2_bam_file, MIN_MAPQ, fasta_file, outfile = args.hap1, args.hap2, args.m, args.f, args.o

    # Make sure that the output file provided can be written to
    try:
        output = open(outfile, 'w+')
        output.close()
        os.remove(outfile)
    except:
        raise Exception("The output file %s cannot be written to." % outfile)

    # Load the hg38 FASTA file with its index
    fasta = pysam.FastaFile(fasta_file)

    # Set to store all splice junctions found
    splice_junctions = set()

    # Read in each BAM file to disover all splice junctions used in the sample
    print("Discovering splice junctions in HAP1 bam...")
    discover_splice_junctions(hap1_bam_file, fasta, MIN_MAPQ, splice_junctions)

    print("Discovering splice junctions in HAP2 bam...")
    discover_splice_junctions(hap2_bam_file, fasta, MIN_MAPQ, splice_junctions)

    print("Making NCLS lookup tables for each chromosome...")

    # Stores starts of splice junctions per chrom and strand
    chrom_to_strand_to_splice_junction_starts = collections.defaultdict(lambda : collections.defaultdict(list))

    # Stores ends of splice junctions per chrom and strand
    chrom_to_strand_to_splice_junction_ends = collections.defaultdict(lambda : collections.defaultdict(list))

    # Make set of chroms that are valid (IE autosomal chromosomes)
    accepted_chroms = set([f"chr{i}" for i in range(1, 23)])

    # Iterate over all splice junctions discovered
    for splice_junction in splice_junctions:
        # Parse out splice junction info
        chrom = splice_junction[0]
        start = splice_junction[1]
        end = splice_junction[2]
        strand = splice_junction[3]

        if chrom in accepted_chroms:
            # Note that NCLS lookup table uses 0-indexed half open coordinates while we are using 1-indexed fully closed coordinates
            chrom_to_strand_to_splice_junction_starts[chrom][strand].append(start - 1)
            chrom_to_strand_to_splice_junction_ends[chrom][strand].append(end)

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

    # Initialize sj2Count and sjRetainedCount, which will store counts, per haplotype, of splice junction usage
    # counts and intron retention counts, respectively
    sj2Count = collections.defaultdict(lambda : collections.defaultdict(int))
    sjRetainedCount = collections.defaultdict(lambda : collections.defaultdict(int))

    # Quantify splice junction usage counts for HAP1 and HAP2
    print("Quantifying splice junctions in HAP1 bam...")
    quantify_splice_junctions(hap1_bam_file, fasta, MIN_MAPQ, splice_junctions, chrom_to_strand_to_splice_junction_lookup, sj2Count, sjRetainedCount, 'HAP1')

    print("Quantifying splice junctions in HAP2 bam...")
    quantify_splice_junctions(hap2_bam_file, fasta, MIN_MAPQ, splice_junctions, chrom_to_strand_to_splice_junction_lookup, sj2Count, sjRetainedCount, 'HAP2')

    print("Calculating final splice junction usage counts...")
    # Counts up all reads that use each splice site that was discovered per haplotype
    splice_site_to_usage_counts = collections.defaultdict(lambda : collections.defaultdict(int))
    for haplotype in sj2Count:
        for splice_junction in sj2Count[haplotype]:
            chrom = splice_junction[0]
            start = splice_junction[1]
            end = splice_junction[2]
            strand = splice_junction[3]

            splice_site_to_usage_counts[haplotype][(chrom, start, strand)] += sj2Count[haplotype][splice_junction]
            splice_site_to_usage_counts[haplotype][(chrom, end, strand)] += sj2Count[haplotype][splice_junction]

    # Construct final output df by filling the dictionary df_dict with data that will be converted to the final output df
    df_dict = collections.defaultdict(dict)
    for splice_junction in tqdm(splice_junctions):
        chrom = splice_junction[0]
        start = splice_junction[1]
        end = splice_junction[2]
        strand = splice_junction[3]

        # HAP1 statistics
        hap1_counts = sj2Count['HAP1'][splice_junction]

        # Subtracting counts because reads covering both splice sites of the current splice junction will be double counted
        hap1_denominator = splice_site_to_usage_counts['HAP1'][(chrom, start, strand)] + splice_site_to_usage_counts['HAP1'][(chrom, end, strand)] - hap1_counts + sjRetainedCount['HAP1'][splice_junction]

        # Same for HAP2
        hap2_counts = sj2Count['HAP2'][splice_junction]
        hap2_denominator = splice_site_to_usage_counts['HAP2'][(chrom, start, strand)] + splice_site_to_usage_counts['HAP2'][(chrom, end, strand)] - hap2_counts + sjRetainedCount['HAP2'][splice_junction]

        # Only calculate splice junction usage of the denominator > 0 for both HAP1 and HAP2
        if hap1_denominator > 0 and hap2_denominator > 0:
            splice_junction_str = f"{chrom}_{start}_{end}_{strand}"
            df_dict['HAP1 Usage Counts'][splice_junction_str] = hap1_counts
            df_dict['HAP1 Total Counts'][splice_junction_str] = hap1_denominator
            df_dict['HAP2 Usage Counts'][splice_junction_str] = hap2_counts
            df_dict['HAP2 Total Counts'][splice_junction_str] = hap2_denominator

    print("Writing results to output file...")
    # Convert df_dict to pandas dataframe and sort rows of the df by Chrom, Start, and End
    outDF = pd.DataFrame(df_dict)

    # Save outDF to outfile
    outDF.to_csv(outfile, sep='\t')

    print('Done')


if __name__ == '__main__':
    main()
