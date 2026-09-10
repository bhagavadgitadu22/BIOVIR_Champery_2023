"""Split a FASTA into deterministic, approximately residue-balanced shards."""

import csv
import os
import shutil
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

from Bio import SeqIO

source = Path(str(snakemake.input.proteins))
gff = Path(str(snakemake.input.gff))
destination = Path(str(snakemake.output.shards))
maximum = int(snakemake.params.shard_count)
if maximum < 1:
    raise ValueError("shard_count must be positive")

records = list(SeqIO.parse(source, "fasta"))
if not records:
    raise ValueError(f"Protein FASTA contains no sequences: {source}")
identifiers = [record.id for record in records]
duplicates = sorted(name for name, count in Counter(identifiers).items() if count > 1)
if duplicates:
    raise ValueError(f"Duplicate protein IDs in {source}: {duplicates[:10]}")
if any(len(record.seq) == 0 for record in records):
    raise ValueError(f"Protein FASTA contains an empty sequence: {source}")

protein_to_contig = {}
with gff.open() as handle:
    for line_number, line in enumerate(handle, 1):
        if not line.strip() or line.startswith("#"):
            continue
        fields = line.rstrip("\n").split("\t")
        if len(fields) != 9:
            raise ValueError(f"Malformed GFF row in {gff}:{line_number}")
        if fields[2].lower() != "cds":
            continue
        attributes = {}
        for item in fields[8].split(";"):
            if "=" in item:
                key, value = item.split("=", 1)
                attributes[key.strip().lower()] = value.strip()
        for key in ("id", "locus_tag", "protein_id"):
            protein_id = attributes.get(key)
            if not protein_id:
                continue
            previous = protein_to_contig.setdefault(protein_id, fields[0])
            if previous != fields[0]:
                raise ValueError(f"Protein {protein_id!r} maps to multiple GFF contigs")

groups = defaultdict(list)
missing = []
for original_index, record in enumerate(records):
    contig = protein_to_contig.get(record.id)
    if contig is None:
        missing.append(record.id)
    else:
        groups[contig].append((original_index, record))
if missing:
    raise ValueError(
        f"{len(missing)} protein IDs are absent from Pharokka CDS attributes in {gff}: {missing[:10]}"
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
        writer.writerow(("chunk", "file", "contig_count", "sequence_count", "residues"))
        for index, shard in enumerate(shards):
            chunk = f"{index:03d}"
            path = staged / f"{chunk}.faa"
            ordered_records = [record for _, record in sorted(shard)]
            written = SeqIO.write(ordered_records, path, "fasta")
            if written != len(ordered_records) or written == 0:
                raise ValueError(f"Failed to write non-empty protein shard {chunk}")
            contig_count = len({protein_to_contig[record.id] for record in ordered_records})
            writer.writerow((chunk, path.name, contig_count, written, residues[index]))
    if destination.exists():
        shutil.rmtree(destination)
    os.replace(staged, destination)
    staged = None
finally:
    if staged is not None:
        shutil.rmtree(staged, ignore_errors=True)
