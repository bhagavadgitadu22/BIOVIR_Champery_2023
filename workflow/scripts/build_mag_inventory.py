#!/usr/bin/env python3
"""Inventory representative MAG FASTAs directly from finalBins."""

import argparse
import csv
from collections import Counter
from pathlib import Path

FASTA_SUFFIXES = {".fa", ".fna", ".fasta"}

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bins", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--allow-empty", action="store_true", help="Write a header-only inventory if no MAGs passed QC")
    args = parser.parse_args()

    bins = Path(args.bins)
    if not bins.is_dir():
        raise FileNotFoundError(f"Representative MAG directory not found: {bins}")
    fastas = sorted(
        path for path in bins.iterdir()
        if path.is_file() and path.suffix.lower() in FASTA_SUFFIXES
    )
    if not fastas and not args.allow_empty:
        raise ValueError(f"No representative MAG FASTAs found in {bins}")
    names = [path.stem for path in fastas]
    duplicates = sorted(name for name, count in Counter(names).items() if count > 1)
    if duplicates:
        raise ValueError("Duplicate representative MAG names: " + ", ".join(duplicates[:10]))
    unsafe = [
        name for name in names
        if name in {".", ".."} or any(character.isspace() for character in name)
        or "/" in name or "\\" in name
    ]
    if unsafe:
        raise ValueError("Unsafe representative MAG names: " + ", ".join(unsafe[:10]))
    fasta_by_name = dict(zip(names, fastas))

    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["MAG", "FASTA"])
        for name in names:
            writer.writerow([name, fasta_by_name[name]])

if __name__ == "__main__":
    main()
