#!/usr/bin/env python3
"""Sum mean coverage of joint-catalog references by USCG category."""

import argparse
import csv
import math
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
    parser.add_argument("--coverage", nargs="?")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    categories, lengths = {}, {}
    with open(args.hits, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not {"Gene", "Category", "Length"}.issubset(reader.fieldnames or []):
            raise ValueError(f"Missing Gene/Category/Length columns in {args.hits}")
        for row in reader:
            gene = row["Gene"]
            if gene in categories:
                raise ValueError(f"Duplicate catalog gene {gene!r}")
            categories[gene] = CATEGORY_ALIASES.get(row["Category"], row["Category"])
            lengths[gene] = int(row["Length"])
            if lengths[gene] <= 0:
                raise ValueError(f"Invalid marker length for {gene!r}")

    coverage = {}
    if categories and not args.coverage:
        raise ValueError("Coverage is required when USCG catalog genes are present")
    if args.coverage:
        with open(args.coverage, newline="") as handle:
            reader = csv.reader(handle, delimiter="\t")
            header = next(reader, None)
            if not header or len(header) != 4 or not all(
                column.endswith(suffix)
                for column, suffix in zip(header[1:], (" Mean", " Read Count", " Covered Fraction"))
            ):
                raise ValueError(f"Expected CoverM mean/count/covered_fraction columns: {args.coverage}")
            for line_number, row in enumerate(reader, start=2):
                if len(row) != 4 or row[0] in coverage or row[0] not in categories:
                    raise ValueError(f"Invalid CoverM row {line_number} in {args.coverage}")
                depth, reads, breadth = map(float, row[1:])
                if (
                    not all(math.isfinite(value) for value in (depth, reads, breadth))
                    or depth < 0 or reads < 0 or not reads.is_integer() or not 0 <= breadth <= 1
                ):
                    raise ValueError(f"Invalid coverage values on row {line_number} in {args.coverage}")
                coverage[row[0]] = (depth, int(reads), breadth)

    missing = sorted(set(categories) - set(coverage))
    if missing:
        raise ValueError(f"Coverage is missing for {len(missing)} USCG genes; first: {missing[:5]}")

    sums = defaultdict(float)
    gene_counts = defaultdict(int)
    mapped_reads = defaultdict(int)
    covered_bases = defaultdict(float)
    reference_bases = defaultdict(int)
    for gene, category in categories.items():
        depth, reads, breadth = coverage[gene]
        # Sum mapped bases / reference length, rather than dividing by catalog length.
        sums[category] += depth
        gene_counts[category] += depth > 0
        mapped_reads[category] += reads
        covered_bases[category] += breadth * lengths[gene]
        reference_bases[category] += lengths[gene]

    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["Category", "Sum", "Gene_count", "Mapped_reads", "Covered_bases", "Reference_bases"])
        for category in sorted(sums):
            writer.writerow([category, sums[category], gene_counts[category], mapped_reads[category], covered_bases[category], reference_bases[category]])

if __name__ == "__main__":
    main()
