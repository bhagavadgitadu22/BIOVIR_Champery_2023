"""Read proportions by DeepMicroClass argmax label (not organism abundance).

Each primary alignment represents one read end; secondary/supplementary
alignments are excluded. Missing predictions and tied maxima are Unclassified.
Relative abundance is normalized over all primary reads in the BAM, including
separate Unclassified (mapped without a unique label) and Unmapped categories.
Undefined fractions (empty denominators) are written as NA.
"""

import argparse
import csv
import math
import subprocess
from collections import Counter

CLASSES = ("Eukaryote", "EukaryoteVirus", "Plasmid", "Prokaryote", "ProkaryoteVirus")

def read_predictions(path):
    labels = {}
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"Sequence Name", *CLASSES}
        if not required.issubset(reader.fieldnames or []):
            raise ValueError(f"Prediction table must contain {sorted(required)}")
        for row in reader:
            name = row["Sequence Name"].strip().split()[0]
            if name in labels:
                raise ValueError(f"Duplicate prediction for {name}")
            scores = [float(row[label]) for label in CLASSES]
            if not all(math.isfinite(score) for score in scores):
                raise ValueError(f"Non-finite prediction score for {name}")
            winners = [label for label, score in zip(CLASSES, scores) if score == max(scores)]
            labels[name] = winners[0] if len(winners) == 1 else "Unclassified"
    return labels

def count_reads(bam, labels):
    counts = Counter()
    # Stream SAM records without requiring a BAM index or loading reads in memory.
    with subprocess.Popen(
        ["samtools", "view", "-F", "2304", str(bam)],
        stdout=subprocess.PIPE, text=True,
    ) as process:
        for line in process.stdout:
            fields = line.split("\t", 3)
            label = "Unmapped" if int(fields[1]) & 4 else labels.get(fields[2], "Unclassified")
            counts[label] += 1
        if process.wait():
            raise RuntimeError(f"samtools view failed for {bam}")
    return counts

def fraction(count, total):
    return f"{count / total:.10g}" if total else "NA"

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--bam", required=True)
    parser.add_argument("--predictions", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    counts = count_reads(args.bam, read_predictions(args.predictions))
    total = sum(counts.values())
    with open(args.output, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["Sample", "Class", "Read_count", "Relative_abundance"])
        for label in (*CLASSES, "Unclassified", "Unmapped"):
            writer.writerow([
                args.sample, label, counts[label],
                fraction(counts[label], total),
            ])

if __name__ == "__main__":
    main()
