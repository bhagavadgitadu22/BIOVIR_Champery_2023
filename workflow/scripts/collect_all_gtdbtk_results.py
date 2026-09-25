"""Combine per-assembly GTDB-Tk summaries using the pooled MAG naming scheme."""

import argparse
import csv
from pathlib import Path


REQUIRED_COLUMNS = ["user_genome", "classification"]
FASTA_SUFFIXES = {".fa", ".fna", ".fasta"}


def read_summary(path):
    with Path(path).open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = list(reader.fieldnames or [])
        if not set(REQUIRED_COLUMNS).issubset(fields):
            raise ValueError(f"Missing GTDB-Tk columns in {path}")
        rows = list(reader)
    return fields, rows


def write_summary(path, fields, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def ensure_summaries(bac, arc):
    """After a successful run, materialize an empty table for an absent domain."""
    paths = [Path(bac), Path(arc)]
    if not any(path.is_file() for path in paths):
        raise FileNotFoundError("GTDB-Tk produced neither bacterial nor archaeal summary")
    for path in paths:
        if path.is_file():
            read_summary(path)
    for path in paths:
        if not path.exists():
            write_summary(path, REQUIRED_COLUMNS, [])


def collect(assemblies, bac_reports, arc_reports, bac_output, arc_output):
    if len(assemblies) != len(bac_reports) or len(assemblies) != len(arc_reports):
        raise ValueError("Assembly and GTDB-Tk report counts differ")
    if len(set(assemblies)) != len(assemblies):
        raise ValueError("Duplicate assembly names")
    seen = set()
    combined = []
    for reports, output in ((bac_reports, bac_output), (arc_reports, arc_output)):
        fields = list(REQUIRED_COLUMNS)
        rows = []
        for assembly, path in zip(assemblies, reports):
            columns, records = read_summary(path)
            fields.extend(column for column in columns if column not in fields)
            for row in records:
                original = row["user_genome"]
                if not original:
                    raise ValueError(f"Empty MAG name in {path}")
                name = Path(original)
                original = name.stem if name.suffix.lower() in FASTA_SUFFIXES else name.name
                name = f"{assembly}_{original}"
                if name in seen:
                    raise ValueError(f"Duplicate pooled GTDB-Tk MAG name: {name}")
                seen.add(name)
                row["user_genome"] = name
                rows.append(row)
        combined.append((output, fields, sorted(rows, key=lambda row: row["user_genome"])))
    for output, fields, rows in combined:
        write_summary(output, fields, rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ensure-summaries", nargs=2, metavar=("BACTERIAL", "ARCHAEAL"), required=True)
    args = parser.parse_args()
    ensure_summaries(*args.ensure_summaries)


if "snakemake" in globals():
    collect(snakemake.params.assemblies, snakemake.input.bac, snakemake.input.arc,
            snakemake.output.bac, snakemake.output.arc)
elif __name__ == "__main__":
    main()
