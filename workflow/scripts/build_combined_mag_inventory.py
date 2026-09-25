#!/usr/bin/env python3
"""Combine final representatives and namespace contigs in their analysis copies."""
import argparse
import csv
import shutil
from pathlib import Path


def build(prokaryotic, eukaryotic, inventory, bins):
    rows = []
    seen_mags = set()
    for genome_type, source in (("prokaryotic", prokaryotic), ("eukaryotic", eukaryotic)):
        with open(source) as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                mag = row["MAG"]
                if mag in seen_mags:
                    raise ValueError(f"Duplicate MAG ID across inventories: {mag}")
                seen_mags.add(mag)
                rows.append(dict(MAG=mag, FASTA=str(Path(bins) / f"{mag}.fa"),
                                 Genome_type=genome_type, Source_FASTA=row["FASTA"]))
    bins = Path(bins)
    if bins.exists():
        shutil.rmtree(bins)
    bins.mkdir(parents=True)
    seen_contigs = set()
    for row in rows:
        with open(row["Source_FASTA"]) as source, open(row["FASTA"], "w") as target:
            for line in source:
                if line.startswith(">"):
                    original = line[1:].split()[0]
                    contig = f"{row['MAG']}_{original}"
                    if contig in seen_contigs:
                        raise ValueError(f"Duplicate analysis contig ID: {contig}")
                    seen_contigs.add(contig)
                    target.write(f">{contig} original_contig={original}\n")
                else:
                    target.write(line)
    with open(inventory, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["MAG", "FASTA", "Genome_type", "Source_FASTA"],
                                delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("prokaryotic", "eukaryotic", "inventory", "bins"):
        parser.add_argument("--" + name, required=True)
    build(**vars(parser.parse_args()))
