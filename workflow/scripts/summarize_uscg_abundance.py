#!/usr/bin/env python3
"""Summarize per-marker USCG abundance tables for each sample."""

import argparse
import csv
import statistics
from pathlib import Path


PREFIX = "counts_per_category_uscg_"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True)
    parser.add_argument("counts", nargs="+")
    args = parser.parse_args()

    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", newline="") as target:
        writer = csv.writer(target, delimiter="\t", lineterminator="\n")
        writer.writerow([
            "Sample", "MaxUSCG", "MeanUSCG", "MedianUSCG",
            "Observed_marker_categories", "Duplicated_marker_categories",
        ])
        for filename in args.counts:
            path = Path(filename)
            sample = path.stem
            if sample.startswith(PREFIX):
                sample = sample[len(PREFIX):]
            with path.open(newline="") as source:
                reader = csv.DictReader(source, delimiter="\t")
                required = {"Sum", "Gene_count"}
                missing = required - set(reader.fieldnames or [])
                if missing:
                    raise ValueError(f"Missing columns in {path}: {sorted(missing)}")
                rows = list(reader)
                values = [float(row["Sum"]) for row in rows if row["Sum"]]
            if not values:
                raise ValueError(f"No USCG marker abundances found for sample {sample!r}")
            writer.writerow([
                sample,
                max(values),
                statistics.fmean(values),
                statistics.median(values),
                len(rows),
                sum(int(row["Gene_count"]) > 1 for row in rows),
            ])


if __name__ == "__main__":
    main()
