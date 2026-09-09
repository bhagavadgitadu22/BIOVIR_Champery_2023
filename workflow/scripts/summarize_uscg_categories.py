#!/usr/bin/env python3
"""Sum marker coverage by category from one best HMM hit per gene."""

import argparse
import csv
from collections import defaultdict
from pathlib import Path


CATEGORY_ALIASES = {
    "Ribosomal_L24e": "ribosomal_L24",
    "Ribosomal_S17e": "Ribosomal_S17",
    "Ribosomal_S19e": "Ribosomal_S19",
    "Ribosomal_S3Ae": "Ribosomal_S3_C",
    "Ribosomal_S8e": "Ribosomal_S8",
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--hits", required=True)
    parser.add_argument("--coverage", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    with open(args.hits, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not {"Gene", "Category"}.issubset(reader.fieldnames or []):
            raise ValueError(f"Missing Gene/Category columns in {args.hits}")
        categories = {
            row["Gene"]: CATEGORY_ALIASES.get(row["Category"], row["Category"])
            for row in reader
        }

    coverage = {}
    with open(args.coverage, newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader, None)
        if not header or len(header) < 2:
            raise ValueError(f"Malformed CoverM table: {args.coverage}")
        for line_number, row in enumerate(reader, start=2):
            if len(row) < 2:
                raise ValueError(f"Malformed CoverM row {line_number} in {args.coverage}")
            coverage[row[0]] = float(row[1])

    missing = sorted(set(categories) - set(coverage))
    if missing:
        raise ValueError(
            f"Coverage is missing for {len(missing)} USCG genes; first: {missing[:5]}"
        )

    sums = defaultdict(float)
    gene_counts = defaultdict(int)
    for gene, category in categories.items():
        sums[category] += coverage[gene]
        gene_counts[category] += 1

    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["Category", "Sum", "Gene_count"])
        for category in sorted(sums):
            writer.writerow([category, sums[category], gene_counts[category]])


if __name__ == "__main__":
    main()
