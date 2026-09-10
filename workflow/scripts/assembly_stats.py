#!/usr/bin/env python3
import argparse
import gzip

def open_file(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "r")

def count_fastq_reads(path):
    """Count FASTQ records. For R1, this equals the number of read pairs."""
    n_lines = 0

    with open_file(path) as f:
        for _ in f:
            n_lines += 1

    if n_lines % 4 != 0:
        raise ValueError(f"{path}: FASTQ line count is not divisible by 4")
    
    return n_lines // 4

def fasta_stats(path):
    lengths = []
    gc_counts = []
    seq = []

    def store_sequence(sequence):
        if not sequence:
            return
        sequence = "".join(sequence).upper()
        lengths.append(len(sequence))
        gc_counts.append(sequence.count("G") + sequence.count("C"))

    with open_file(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                store_sequence(seq)
                seq = []
            else:
                seq.append(line)
        store_sequence(seq)

    return lengths, gc_counts

def gc_percent(lengths, gc_counts):
    total_length = sum(lengths)

    if total_length == 0:
        return 0.0

    return 100 * sum(gc_counts) / total_length

def n50_l50(lengths):
    if not lengths:
        return 0, 0
    
    lengths = sorted(lengths, reverse=True)
    half = sum(lengths) / 2
    cumulative = 0

    for i, length in enumerate(lengths, start=1):
        cumulative += length
        if cumulative >= half:
            return length, i

    return 0, 0

parser = argparse.ArgumentParser()

parser.add_argument("--assembly", required=True)
parser.add_argument("--contigs", required=True)
parser.add_argument("--r1", required=True)
parser.add_argument("--output", required=True)
parser.add_argument("--min-length", type=int, default=10_000)

args = parser.parse_args()

# Read pairs = number of R1 reads
n_read_pairs = count_fastq_reads(args.r1)

# Assembly statistics
lengths, gc_counts = fasta_stats(args.contigs)

total_contigs = len(lengths)
total_bases = sum(lengths)
total_gc = gc_percent(lengths, gc_counts)

# >= 10 kbp statistics
long_lengths = []
long_gc_counts = []

for length, gc in zip(lengths, gc_counts):
    if length >= args.min_length:
        long_lengths.append(length)
        long_gc_counts.append(gc)

n_long = len(long_lengths)
bases_long = sum(long_lengths)
gc_long = gc_percent(long_lengths, long_gc_counts)

n50, l50 = n50_l50(long_lengths)

header = [
    "Sample",
    "Total_preprocessed_read_pairs",
    "Number_assembled_contigs",
    "Total_assembled_bases_bp",
    "GC_percent",
    "Number_contigs_ge_10kbp",
    "Assembled_bases_contigs_ge_10kbp_bp",
    "GC_percent_contigs_ge_10kbp",
    "N50_contigs_ge_10kbp_bp",
    "L50_contigs_ge_10kbp",
]

values = [
    args.assembly,
    n_read_pairs,
    total_contigs,
    total_bases,
    f"{total_gc:.2f}",
    n_long,
    bases_long,
    f"{gc_long:.2f}",
    n50,
    l50,
]

with open(args.output, "w") as f:
    f.write("\t".join(header) + "\n")
    f.write("\t".join(map(str, values)) + "\n")
