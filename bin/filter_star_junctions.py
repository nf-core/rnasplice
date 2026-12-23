#!/usr/bin/env python3
"""
Merge and filter the splice junctions found by the first pass of STAR.

The input is one SJ.out.tab file per sample. The output is a single table for the STAR
option --sjdbFileChrStartEnd, which reads the first four columns: chromosome, first base
of the intron, last base of the intron, and strand.

A junction is kept if all of these are true:
  - it is not already annotated
  - it is not on an excluded chromosome
  - its intron motif is allowed
  - at least MIN_SAMPLES samples each have at least MIN_UNIQUE_READS uniquely mapping reads

The output is a single unified junctions file with no header. Columns 1 to 10 are those of
the STAR script sjCollapseSamples.awk, and column 11 is added:
  1-6  same as in SJ.out.tab
  7    total number of uniquely mapping reads, over all samples
  8    total number of multi-mapping reads, over all samples
  9    maximum spliced alignment overhang
  10   number of samples in which the junction was detected
  11   number of samples with at least MIN_UNIQUE_READS uniquely mapping reads (supporting samples)

Columns 7 to 10 include the samples with fewer than MIN_UNIQUE_READS uniquely mapping
reads. Column 11 is the number that MIN_SAMPLES is compared with.
"""

import argparse             #standard lib
from pathlib import Path    # standard lib


# Number of columns in SJ.out.tab, as described in the STAR manual
SJ_COLUMN_COUNT = 9

# Value of column 6 in SJ.out.tab for a junction that is not annotated
UNANNOTATED = "0"

# Values of column 5 in SJ.out.tab. 0: non-canonical, 1: GT/AG, 2: CT/AC, 3: GC/AG, 4: CT/GC, 5: AT/AC, 6: GT/AT
VALID_MOTIFS = {"0", "1", "2", "3", "4", "5", "6"}


def parse_comma_list(text):
    """Split comma-separated text into a set of values, without empty values."""
    values = set()
    for value in text.split(","):
        value = value.strip()
        if value:
            values.add(value)
    return values


def parse_motifs(text):
    """Split comma-separated motif codes into a set, and check each code."""
    motifs = parse_comma_list(text)
    if not motifs: #check if set is empty
        raise argparse.ArgumentTypeError("at least one motif code is required")
    for motif in motifs:
        if motif not in VALID_MOTIFS:
            raise argparse.ArgumentTypeError(f"'{motif}' is not a motif code from 0 to 6")
    return motifs


def add_junctions(path, junctions, exclude_chroms, allowed_motifs, min_unique_reads):
    """Add the junctions of one sample to the junctions dictionary."""
    with path.open() as handle:
        for line_number, line in enumerate(handle, start=1):
            fields = line.rstrip("\n").split("\t")
            if len(fields) != SJ_COLUMN_COUNT:
                raise ValueError(f"{path}, line {line_number}: expected {SJ_COLUMN_COUNT} columns, found {len(fields)}")

            chrom, start, end, strand, motif, annotated = fields[:6]
            unique_reads = int(fields[6])
            multimapping_reads = int(fields[7])
            overhang = int(fields[8])

            if annotated != UNANNOTATED:
                continue
            if chrom in exclude_chroms:
                continue
            if motif not in allowed_motifs:
                continue

            key = (chrom, int(start), int(end), strand, motif)
            if key not in junctions:
                junctions[key] = {
                    "unique_reads": 0,
                    "multimapping_reads": 0,
                    "max_overhang": 0,
                    "detected_samples": 0,
                    "supporting_samples": 0,
                }

            junction = junctions[key]
            junction["unique_reads"] += unique_reads  #reads are counted regardless of whether they meet MIN_UNIQUE_READS
            junction["multimapping_reads"] += multimapping_reads
            junction["max_overhang"] = max(junction["max_overhang"], overhang)
            junction["detected_samples"] += 1
            if unique_reads >= min_unique_reads:  # Sample is only considered a supporting sample if MIN_UNIQUE_READS is met
                junction["supporting_samples"] += 1


def write_junctions(path, junctions, min_samples):
    """Write the junctions with enough supporting samples, and return how many were written."""
    written = 0
    with path.open("w") as handle:
        # Sorted so that the order of the input files does not change the output
        for key in sorted(junctions):
            junction = junctions[key]
            if junction["supporting_samples"] < min_samples:
                continue

            chrom, start, end, strand, motif = key
            row = [
                chrom,
                start,
                end,
                strand,
                motif,
                UNANNOTATED,
                junction["unique_reads"],
                junction["multimapping_reads"],
                junction["max_overhang"],
                junction["detected_samples"],
                junction["supporting_samples"],
            ]
            handle.write("\t".join(str(value) for value in row) + "\n")
            written += 1
    return written


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--junctions", type=Path, nargs="+", required=True, help="SJ.out.tab files from the first pass of STAR, one per sample")
    parser.add_argument("--output", type=Path, required=True, help="merged and filtered junction file to write")
    parser.add_argument("--exclude-chroms",type=parse_comma_list,default="chrM,MT",help="comma-separated chromosomes to remove (default: %(default)s)")
    parser.add_argument("--allowed-motifs", type=parse_motifs, default="1,2,3,4,5,6", help="comma-separated motif codes to keep; 0 is non-canonical (default: %(default)s)")
    parser.add_argument("--min-unique-reads", type=int, default=1, help="uniquely mapping reads a sample needs to support a junction (default: %(default)s)")
    parser.add_argument("--min-samples", type=int, default=1, help="supporting samples a junction needs (default: %(default)s)")
    args = parser.parse_args()


    if args.min_unique_reads < 1:
        parser.error(f"min-unique-reads must be a positive integer but {str(args.min_unique_reads)} was chosen")

    if args.min_samples < 1:
        parser.error(f"min-samples must be a positive integer but {str(args.min_samples)} was chosen")

    # No junction can reach this threshold, so stop instead of writing an empty file
    if args.min_samples > len(args.junctions):
        parser.error(f"--min-samples is {args.min_samples}, but there are only {len(args.junctions)} junction files")

    junctions = {}
    for junction_file in args.junctions:
        add_junctions(junction_file, junctions, args.exclude_chroms, args.allowed_motifs, args.min_unique_reads)

    written = write_junctions(args.output, junctions, args.min_samples)
    print(f"Wrote {written} junctions from {len(args.junctions)} samples to {args.output}")
