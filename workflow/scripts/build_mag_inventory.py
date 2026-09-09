#!/usr/bin/env python3
"""Validate representative MAG names and write their native FASTA inventory."""

import argparse
import csv
from collections import Counter
from pathlib import Path


FASTA_SUFFIXES = {".fa", ".fna", ".fasta"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--names", required=True)
    parser.add_argument("--bins", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    names = [line.strip() for line in Path(args.names).read_text().splitlines() if line.strip()]
    if not names:
        raise ValueError(f"No representative MAG names found in {args.names}")
    counts = Counter(names)
    duplicates = sorted(name for name, count in counts.items() if count > 1)
    if duplicates:
        raise ValueError("Duplicate representative MAG names: " + ", ".join(duplicates[:10]))
    unsafe = [
        name for name in names
        if name in {".", ".."} or any(character.isspace() for character in name)
        or "/" in name or "\\" in name
    ]
    if unsafe:
        raise ValueError("Unsafe representative MAG names: " + ", ".join(unsafe[:10]))

    bins = Path(args.bins)
    if not bins.is_dir():
        raise FileNotFoundError(f"Representative MAG directory not found: {bins}")
    fasta_by_name = {
        path.stem: path
        for path in bins.iterdir()
        if path.is_file() and path.suffix.lower() in FASTA_SUFFIXES
    }
    missing = sorted(set(names) - set(fasta_by_name))
    unexpected = sorted(set(fasta_by_name) - set(names))
    if missing or unexpected:
        details = []
        if missing:
            details.append(f"missing FASTAs: {missing[:10]}")
        if unexpected:
            details.append(f"unexpected FASTAs: {unexpected[:10]}")
        raise ValueError("Representative MAG inventory mismatch; " + "; ".join(details))

    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["MAG", "FASTA"])
        for name in names:
            writer.writerow([name, fasta_by_name[name]])


if __name__ == "__main__":
    main()
