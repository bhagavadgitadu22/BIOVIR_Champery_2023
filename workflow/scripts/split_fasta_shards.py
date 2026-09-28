"""Split a FASTA into deterministic, approximately residue-balanced shards."""

import csv
import os
import re
import shutil
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

from Bio import SeqIO

protein_inputs = snakemake.input.proteins
sources = [Path(str(path)) for path in (
    [protein_inputs] if isinstance(protein_inputs, (str, os.PathLike)) else protein_inputs
)]
source = ", ".join(map(str, sources))
destination = Path(str(snakemake.output.shards))
maximum = int(snakemake.params.shard_count)
if maximum < 1:
    raise ValueError("shard_count must be positive")

records = [record for path in sources for record in SeqIO.parse(path, "fasta")]
if not records:
    raise ValueError(f"Protein FASTA contains no sequences: {source}")
identifiers = [record.id for record in records]
duplicates = sorted(name for name, count in Counter(identifiers).items() if count > 1)
if duplicates:
    raise ValueError(f"Duplicate protein IDs in {source}: {duplicates[:10]}")
if any(len(record.seq) == 0 for record in records):
    raise ValueError(f"Protein FASTA contains an empty sequence: {source}")

groups = defaultdict(list)
protein_to_virus = {}
malformed = []
protein_id_pattern = re.compile(r"^(.+)_CDS_\d+$")
for original_index, record in enumerate(records):
    match = protein_id_pattern.fullmatch(record.id)
    if match is None:
        malformed.append(record.id)
        continue
    virus_name = match.group(1)
    protein_to_virus[record.id] = virus_name
    groups[virus_name].append((original_index, record))
if malformed:
    raise ValueError(
        f"{len(malformed)} protein IDs in {source} do not end with '_CDS_<digits>': "
        f"{malformed[:10]}"
    )

shard_count = min(maximum, len(groups))
shards = [[] for _ in range(shard_count)]
residues = [0] * shard_count
grouped_records = sorted(
    groups.items(),
    key=lambda item: (-sum(len(record.seq) for _, record in item[1]), item[0]),
)
for contig, group in grouped_records:
    shard_index = min(range(shard_count), key=lambda index: (residues[index], index))
    shards[shard_index].extend(group)
    residues[shard_index] += sum(len(record.seq) for _, record in group)

destination.parent.mkdir(parents=True, exist_ok=True)
staged = Path(tempfile.mkdtemp(dir=destination.parent, prefix=f".{destination.name}.", suffix=".tmp"))
try:
    with (staged / "manifest.tsv").open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(("chunk", "file", "virus_count", "sequence_count", "residues"))
        for index, shard in enumerate(shards):
            chunk = f"{index:03d}"
            path = staged / f"{chunk}.faa"
            ordered_records = [record for _, record in sorted(shard)]
            written = SeqIO.write(ordered_records, path, "fasta")
            if written != len(ordered_records) or written == 0:
                raise ValueError(f"Failed to write non-empty protein shard {chunk}")
            virus_count = len({protein_to_virus[record.id] for record in ordered_records})
            writer.writerow((chunk, path.name, virus_count, written, residues[index]))
    if destination.exists():
        shutil.rmtree(destination)
    os.replace(staged, destination)
    staged = None
finally:
    if staged is not None:
        shutil.rmtree(staged, ignore_errors=True)
