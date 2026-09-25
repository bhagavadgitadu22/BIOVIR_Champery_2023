#!/usr/bin/env python3
"""Combine gRodon model outputs by column name (model-specific fields can differ)."""
import argparse
import csv


def collect(inputs, output):
    rows, columns = [], []
    for path in inputs:
        with open(path, newline="") as handle:
            reader = csv.DictReader(handle)
            columns.extend(column for column in reader.fieldnames if column not in columns)
            rows.extend(reader)
    with open(output, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", nargs="+", required=True)
    parser.add_argument("--output", required=True)
    collect(**vars(parser.parse_args()))
