#!/usr/bin/env python3
"""Select the best full-sequence HMMER hit for each predicted gene."""

import argparse
import csv
from pathlib import Path


def read_best_hits(path):
    best = {}
    with Path(path).open() as handle:
        for line_number, line in enumerate(handle, start=1):
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.split(maxsplit=18)
            if len(fields) < 6:
                raise ValueError(f"Malformed HMMER tblout line {line_number} in {path}")
            gene, category = fields[0], fields[2]
            try:
                evalue = float(fields[4])
                score = float(fields[5])
            except ValueError as error:
                raise ValueError(
                    f"Invalid full-sequence score on line {line_number} in {path}"
                ) from error
            candidate = (score, -evalue, category)
            current = best.get(gene)
            if current is None or candidate[:2] > current[:2] or (
                candidate[:2] == current[:2] and category < current[2]
            ):
                best[gene] = candidate
    return best


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tblout", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    hits = read_best_hits(args.tblout)
    if not hits:
        raise ValueError(f"No USCG hits found in {args.tblout}")
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["Gene", "Category", "Full_sequence_Evalue", "Full_sequence_score"])
        for gene in sorted(hits):
            score, negative_evalue, category = hits[gene]
            writer.writerow([gene, category, -negative_evalue, score])


if __name__ == "__main__":
    main()
