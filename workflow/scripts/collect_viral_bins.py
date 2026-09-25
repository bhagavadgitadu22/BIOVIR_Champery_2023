#!/usr/bin/env python3
"""Select virus-rich raw bins and report contig-level detection evidence."""
import argparse
import csv
import math
from pathlib import Path
import shutil
import re
from build_viral_statistics import deepmicroclass_tables, DMC_CLASSES

REQUIRED = [
    "Assembly", "Source_binner", "Original_bin_ID", "Source_FASTA",
    "Contig_count", "Total_length", "Hard_fraction_EukaryoteVirus", "Hard_fraction_ProkaryoteVirus",
]
SELECTION_EXTRA = ["Name", "Hard_fraction_viral", "Selected", "Native_FASTA", "DeepMicroClass_viral_contig_count", "geNomad_viral_contig_count", "Both_viral_contig_count"]
def read_table(path):
    with Path(path).open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return list(reader.fieldnames or []), list(reader)


def write_table(path, fields, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def read_fasta(path):
    records, pieces, name = [], [], None
    seen = set()
    with Path(path).open() as handle:
        for line in handle:
            if not line.strip():
                continue
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(pieces)))
                name = line[1:].split()[0]
                if name in seen:
                    raise ValueError(f"Duplicate contig {name!r} in {path}")
                seen.add(name)
                pieces = []
            elif name is None:
                raise ValueError(f"Sequence before FASTA header in {path}")
            else:
                pieces.append("".join(line.split()))
    if name is not None:
        records.append((name, "".join(pieces)))
    if not records or any(not sequence for _, sequence in records):
        raise ValueError(f"Empty FASTA or sequence in {path}")
    return records


def empty_output_directory(path):
    path = Path(path)
    if path.exists():
        shutil.rmtree(path)
    path.mkdir(parents=True)
    return path


def selected_rows(path):
    fields, rows = read_table(path)
    selected = [row for row in rows if row["Selected"] == "True"]
    names = [row["Name"] for row in selected]
    if len(set(names)) != len(names):
        raise ValueError("Duplicate selected viral-bin names")
    return fields, sorted(selected, key=lambda row: row["Name"])


def collect(args):
    if not 0 <= args.min_viral_fraction <= 1:
        raise ValueError("The viral-fraction threshold must be between zero and one")
    fields, rows, names = list(REQUIRED), [], set()
    if len(args.reports) != len(args.predictions) or len(args.reports) != len(args.genomad_reports):
        raise ValueError("Provide one DeepMicroClass and geNomad report per assembly report")
    evidence = {}
    for report, prediction, genomad in zip(args.reports, args.predictions, args.genomad_reports):
        scores = deepmicroclass_tables([prediction])
        viral = set()
        for name, row in scores.items():
            values = [float(row[c]) for c in DMC_CLASSES]
            maximum = max(values)
            if maximum > 0 and values.count(maximum) == 1 and DMC_CLASSES[values.index(maximum)] in ("EukaryoteVirus", "ProkaryoteVirus"):
                viral.add(name)
        _, calls = read_table(genomad)
        detected = {re.sub(r"\|provirus_\d+_\d+$", "", row["seq_name"]) for row in calls}
        evidence[report] = (viral, detected)
    for report in args.reports:
        columns, records = read_table(report)
        missing = set(REQUIRED) - set(columns)
        if missing:
            raise ValueError(f"Missing domain-report columns in {report}: {sorted(missing)}")
        fields.extend(column for column in columns if column not in fields)
        for row in records:
            name = f"{row['Assembly']}_{row['Source_binner']}_{row['Original_bin_ID']}"
            if name in names:
                raise ValueError(f"Duplicate viral-bin name: {name}")
            if any(c.isspace() for c in name) or "/" in name or "\\" in name:
                raise ValueError(f"Unsafe viral-bin name: {name}")
            names.add(name)
            fractions = [float(row[f"Hard_fraction_{domain}Virus"]) for domain in ("Eukaryote", "Prokaryote")]
            if any(not math.isfinite(x) or not 0 <= x <= 1 for x in fractions) or sum(fractions) > 1 + 1e-9:
                raise ValueError(f"Invalid viral fractions for {name}")
            viral_fraction = min(sum(fractions), 1.0)
            selected = viral_fraction > args.min_viral_fraction
            row.update(Name=name, Hard_fraction_viral=f"{viral_fraction:.12g}", Selected=str(selected),
                       Native_FASTA=str((Path(args.bins) / f"{name}.fa").resolve()) if selected else "")
            sequences = read_fasta(row["Source_FASTA"])
            contigs = {name for name, sequence in sequences}
            dmc, genomad = evidence[report]
            row.update(DeepMicroClass_viral_contig_count=len(contigs & dmc),
                       geNomad_viral_contig_count=len(contigs & genomad),
                       Both_viral_contig_count=len(contigs & dmc & genomad))
            if selected:
                if len(sequences) != int(row["Contig_count"]) or sum(len(s) for _, s in sequences) != int(row["Total_length"]):
                    raise ValueError(f"Domain-report count/length does not match FASTA for {name}")
            rows.append(row)
    destination = empty_output_directory(args.bins)
    for row in rows:
        if row["Selected"] == "True":
            shutil.copy2(row["Source_FASTA"], destination / f"{row['Name']}.fa")
    write_table(args.report, fields + SELECTION_EXTRA, sorted(rows, key=lambda row: row["Name"]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("reports", "predictions", "genomad-reports"):
        parser.add_argument("--" + key, nargs="*", default=[])
    parser.add_argument("--min-viral-fraction", type=float, required=True)
    for key in ("bins", "report"):
        parser.add_argument("--" + key, required=True)
    collect(parser.parse_args())


if __name__ == "__main__":
    main()
