"""Split viral nucleotide sequences into deterministic, base-balanced shards."""

import csv
import os
import shutil
import tempfile
from collections import Counter
from pathlib import Path

from Bio import SeqIO


def split(source, destination, maximum=100):
    destination = Path(destination)
    records = list(SeqIO.parse(source, "fasta"))
    if maximum < 1 or not records:
        raise ValueError("iPHoP requires a positive shard count and non-empty FASTA")
    duplicates = [name for name, count in Counter(r.id for r in records).items() if count > 1]
    if duplicates or any(not len(r.seq) for r in records):
        raise ValueError(f"Invalid viral FASTA: empty sequences or duplicate IDs {duplicates[:10]}")
    count = min(maximum, len(records))
    shards = [[] for _ in range(count)]
    bases = [0] * count
    for index, record in sorted(enumerate(records), key=lambda item: (-len(item[1].seq), item[1].id)):
        shard = min(range(count), key=lambda i: (bases[i], i))
        shards[shard].append((index, record))
        bases[shard] += len(record.seq)
    destination.parent.mkdir(parents=True, exist_ok=True)
    staged = Path(tempfile.mkdtemp(dir=destination.parent, prefix=f".{destination.name}."))
    try:
        with (staged / "manifest.tsv").open("w", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(("chunk", "file", "sequence_count", "bases"))
            for index, shard in enumerate(shards):
                chunk = f"{index:03d}"
                filename = f"{chunk}.fa"
                SeqIO.write([record for _, record in sorted(shard)], staged / filename, "fasta")
                writer.writerow((chunk, filename, len(shard), bases[index]))
        if destination.exists():
            shutil.rmtree(destination)
        os.replace(staged, destination)
    finally:
        if staged.exists():
            shutil.rmtree(staged)


if "snakemake" in globals():
    split(str(snakemake.input.viruses), str(snakemake.output.shards), int(snakemake.params.shard_count))
