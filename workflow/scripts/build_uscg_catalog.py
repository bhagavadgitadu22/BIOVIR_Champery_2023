#!/usr/bin/env python3
"""Pool selected USCG genes and remove exact duplicates within each category."""

import argparse
import csv
import subprocess
import tempfile
from contextlib import ExitStack
from pathlib import Path

from summarize_uscg_categories import CATEGORY_ALIASES


def fasta_records(path):
    name, parts = None, []
    with Path(path).open() as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(parts).upper()
                name = line[1:].split()[0]
                parts = []
            elif name is None:
                raise ValueError(f"Sequence before FASTA header in {path}")
            else:
                parts.append(line)
    if name is not None:
        yield name, "".join(parts).upper()


def build_catalog(samples, hits, sequences, output, metadata):
    if not (len(samples) == len(hits) == len(sequences)):
        raise ValueError("Samples, hit tables and sequence files must have equal lengths")
    if len(samples) != len(set(samples)):
        raise ValueError("Duplicate catalog sample names")
    output, metadata = Path(output), Path(metadata)
    output.parent.mkdir(parents=True, exist_ok=True)
    metadata.parent.mkdir(parents=True, exist_ok=True)
    representatives = {}
    with tempfile.TemporaryDirectory(dir=output.parent, prefix=".uscg_catalog.") as directory:
        staging = Path(directory)
        category_files = {}
        with ExitStack() as stack:
            for sample, hit_path, fasta_path in zip(samples, hits, sequences):
                with open(hit_path, newline="") as handle:
                    reader = csv.DictReader(handle, delimiter="\t")
                    if not {"Gene", "Category"}.issubset(reader.fieldnames or []):
                        raise ValueError(f"Missing Gene/Category columns in {hit_path}")
                    categories = {}
                    for row in reader:
                        gene = row["Gene"]
                        if gene in categories:
                            raise ValueError(f"Duplicate selected gene {gene!r} in {hit_path}")
                        categories[gene] = CATEGORY_ALIASES.get(row["Category"], row["Category"])
                seen = set()
                for gene, sequence in fasta_records(fasta_path):
                    if gene in seen:
                        raise ValueError(f"Duplicate gene {gene!r} in {fasta_path}")
                    seen.add(gene)
                    if gene not in categories:
                        raise ValueError(f"Unselected gene {gene!r} in {fasta_path}")
                    if not sequence:
                        raise ValueError(f"Empty gene {gene!r} in {fasta_path}")
                    category = categories[gene]
                    if category not in category_files:
                        path = staging / f"category_{len(category_files):03d}.fna"
                        category_files[category] = (path, stack.enter_context(path.open("w")))
                    identifier = f"uscg_{len(representatives):09d}"
                    representatives[identifier] = (category, len(sequence), sample, gene)
                    category_files[category][1].write(f">{identifier}\n{sequence}\n")
                missing = set(categories) - seen
                if missing:
                    raise ValueError(f"Selected genes missing from {fasta_path}: {sorted(missing)[:10]}")
        if not representatives:
            raise ValueError("No USCG markers found in any sample; cannot build the joint catalog")
        staged_fasta, staged_metadata = staging / "catalog.fna", staging / "catalog.tsv"
        with staged_fasta.open("w") as fasta, staged_metadata.open("w", newline="") as table:
            writer = csv.writer(table, delimiter="\t", lineterminator="\n")
            writer.writerow(["Gene", "Category", "Length", "Source_sample", "Source_gene"])
            for category in sorted(category_files):
                source = category_files[category][0]
                deduplicated = source.with_suffix(".unique.fna")
                # Predicted genes already follow the coding strand: retain non-identical variants.
                subprocess.run(["seqkit", "rmdup", "-s", "-P", "-j", "1", "-o", str(deduplicated), str(source)], check=True)
                for identifier, sequence in fasta_records(deduplicated):
                    fasta.write(f">{identifier}\n{sequence}\n")
                    writer.writerow([identifier, *representatives[identifier]])
        staged_fasta.replace(output)
        staged_metadata.replace(metadata)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--samples", nargs="+", required=True)
    parser.add_argument("--hits", nargs="+", required=True)
    parser.add_argument("--sequences", nargs="+", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--metadata", required=True)
    args = parser.parse_args()
    build_catalog(args.samples, args.hits, args.sequences, args.output, args.metadata)


if __name__ == "__main__":
    main()
