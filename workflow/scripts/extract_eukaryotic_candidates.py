#!/usr/bin/env python3
"""Select whole eukaryotic raw bins with contigs absent from MetaWRAP's bins."""
import argparse
import csv
import math
from pathlib import Path
import shutil

FASTA_SUFFIXES = {".fa", ".fna", ".fasta"}
SELECTION_FIELDS = [
    "Name", "Assembly", "Source_binner", "Original_bin_ID", "Source_FASTA",
    "Contig_count", "Total_length", "MetaWRAP_retained_bases",
    "MetaWRAP_retained_fraction", "Hard_fraction_Eukaryote", "Candidate", "FASTA",
]
def read_table(path, delimiter="\t"):
    with Path(path).open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter=delimiter))

def write_table(path, fields, rows, delimiter="\t"):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter=delimiter, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

def unique_rows(rows):
    result = {}
    for row in rows:
        name = row["Name"]
        if name in result:
            raise ValueError(f"Duplicate MAG name: {name}")
        result[name] = row
    return result

def fastas(directory):
    directory = Path(directory)
    if not directory.is_dir():
        raise FileNotFoundError(directory)
    return sorted(p for p in directory.iterdir() if p.is_file() and p.suffix.lower() in FASTA_SUFFIXES)

def fasta_lengths(path):
    lengths = {}
    name = None
    with Path(path).open() as handle:
        for line in handle:
            if not line.strip():
                continue
            if line.startswith(">"):
                name = line[1:].split()[0]
                if name in lengths:
                    raise ValueError(f"Duplicate contig {name!r} in {path}")
                lengths[name] = 0
            elif name is None:
                raise ValueError(f"Sequence before FASTA header in {path}")
            else:
                lengths[name] += len("".join(line.split()))
    if not lengths or any(length == 0 for length in lengths.values()):
        raise ValueError(f"Empty FASTA or sequence in {path}")
    return lengths

def empty_output_directory(path):
    """Clear a dedicated generated output directory, never an input directory."""
    path = Path(path)
    if path.exists():
        shutil.rmtree(path)
    path.mkdir(parents=True)
    return path

def extract(args):
    domains = {}
    for row in read_table(args.domain_report):
        key = (row["Assembly"], row["Source_binner"], row["Original_bin_ID"])
        if key in domains:
            raise ValueError(f"Duplicate bin in domain report: {key}")
        fraction = float(row["Hard_fraction_Eukaryote"])
        if not math.isfinite(fraction) or not 0 <= fraction <= 1:
            raise ValueError(f"Invalid Eukaryote fraction for {key}")
        domains[key] = fraction
    retained = {}
    for path in fastas(args.refined):
        for contig, length in fasta_lengths(path).items():
            if contig in retained and retained[contig] != length:
                raise ValueError(f"Inconsistent refined contig length: {contig}")
            retained[contig] = length
    rows = []
    names = set()
    for binner in ("metabat2", "comebin", "metacat"):
        for path in fastas(getattr(args, binner)):
            name = f"{args.assembly}_{binner}_{path.stem}"
            if name in names:
                raise ValueError(f"Duplicate MAG name across raw bins: {name}")
            if any(c.isspace() for c in name) or "/" in name or "\\" in name:
                raise ValueError(f"Unsafe MAG name: {name}")
            names.add(name)
            lengths = fasta_lengths(path)
            for contig in lengths.keys() & retained.keys():
                if lengths[contig] != retained[contig]:
                    raise ValueError(f"Raw/refined length mismatch for {contig}")
            total = sum(lengths.values())
            overlap = sum(length for contig, length in lengths.items() if contig in retained)
            key = (args.assembly, binner, path.stem)
            if key not in domains:
                raise ValueError(f"Raw bin is missing from domain report: {key}")
            fraction = domains[key]
            rejected = overlap < total if args.policy == "any_unrepresented" else overlap == 0
            candidate = rejected and fraction > args.min_eukaryote_fraction
            rows.append(dict(zip(SELECTION_FIELDS, [
                name, args.assembly, binner, path.stem, str(path.resolve()),
                len(lengths), total, overlap, f"{overlap / total:.12g}",
                fraction, str(candidate), str((Path(args.bins) / f"{name}.fa").resolve()) if candidate else "",
            ])))
    destination = empty_output_directory(args.bins)
    for row in rows:
        if row["Candidate"] == "True":
            shutil.copy2(row["Source_FASTA"], destination / f"{row['Name']}.fa")
    write_table(args.report, SELECTION_FIELDS, sorted(rows, key=lambda r: r["Name"]))

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("assembly", "refined", "metabat2", "comebin", "metacat", "domain-report", "bins", "report"):
        parser.add_argument("--" + key, required=True)
    parser.add_argument("--policy", choices=["any_unrepresented", "zero_overlap"], required=True)
    parser.add_argument("--min-eukaryote-fraction", type=float, required=True)
    extract(parser.parse_args())


if __name__ == "__main__":
    main()
