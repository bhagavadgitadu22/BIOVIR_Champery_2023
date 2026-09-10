"""Validate and combine sample-specific viral correction outputs."""

import csv
import os
import tempfile
from collections import Counter
from pathlib import Path

def fasta_ids(path, allow_empty=False):
    identifiers = []
    with Path(path).open() as handle:
        for line in handle:
            if line.startswith(">"):
                identifier = line[1:].split()[0]
                if not identifier:
                    raise ValueError(f"Empty FASTA identifier in {path}")
                identifiers.append(identifier)
    if not identifiers and not allow_empty:
        raise ValueError(f"FASTA contains no sequences: {path}")
    duplicates = sorted(name for name, count in Counter(identifiers).items() if count > 1)
    if duplicates:
        raise ValueError(f"Duplicate FASTA identifiers in {path}: {duplicates[:10]}")
    return identifiers

def csv_rows(path):
    with Path(path).open(newline="") as handle:
        reader = csv.DictReader(handle)
        columns = tuple(reader.fieldnames or ())
        if "contig_id" not in columns:
            raise ValueError(f"Correction report lacks contig_id column: {path}")
        rows = list(reader)
    identifiers = [row["contig_id"] for row in rows]
    duplicates = sorted(name for name, count in Counter(identifiers).items() if count > 1)
    if duplicates:
        raise ValueError(f"Duplicate report identifiers in {path}: {duplicates[:10]}")
    return columns, rows, identifiers

def staged_path(destination):
    destination = Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    handle = tempfile.NamedTemporaryFile(
        mode="w", delete=False, dir=destination.parent,
        prefix=f".{destination.name}.", suffix=".tmp",
    )
    handle.close()
    return Path(handle.name)

def combine(inputs, outputs):
    fasta_paths = [Path(str(path)) for path in inputs.corrected]
    concatemer_paths = [Path(str(path)) for path in inputs.concatemer_reports]
    dtr_paths = [Path(str(path)) for path in inputs.dtr_reports]
    if not fasta_paths or not (len(fasta_paths) == len(concatemer_paths) == len(dtr_paths)):
        raise ValueError("Corrected FASTA and report input lists must have the same non-zero length")

    all_ids = []
    concatemer_schema = dtr_schema = None
    concatemer_rows, dtr_rows = [], []
    for fasta, concatemer, dtr in zip(fasta_paths, concatemer_paths, dtr_paths):
        ids = fasta_ids(fasta, allow_empty=True)
        current_concatemer_schema, current_concatemer_rows, concatemer_ids = csv_rows(concatemer)
        current_dtr_schema, current_dtr_rows, dtr_ids = csv_rows(dtr)
        if ids != concatemer_ids or ids != dtr_ids:
            raise ValueError(
                f"FASTA/report ID or order mismatch for {fasta}: "
                f"fasta={ids[:5]}, concatemer={concatemer_ids[:5]}, dtr={dtr_ids[:5]}"
            )
        if concatemer_schema is None:
            concatemer_schema = current_concatemer_schema
            dtr_schema = current_dtr_schema
        elif current_concatemer_schema != concatemer_schema or current_dtr_schema != dtr_schema:
            raise ValueError(f"Correction report schema mismatch for sample FASTA {fasta}")
        all_ids.extend(ids)
        concatemer_rows.extend(current_concatemer_rows)
        dtr_rows.extend(current_dtr_rows)

    duplicates = sorted(name for name, count in Counter(all_ids).items() if count > 1)
    if duplicates:
        raise ValueError(f"Duplicate contig IDs across samples: {duplicates[:10]}")
    if not all_ids:
        raise ValueError("No viral sequences were found in any sample")

    destinations = [Path(str(outputs.corrected)), Path(str(outputs.concatemer_report)), Path(str(outputs.dtr_report))]
    staged = [staged_path(destination) for destination in destinations]
    try:
        with staged[0].open("w") as target:
            for fasta in fasta_paths:
                text = fasta.read_text()
                target.write(text)
                if text and not text.endswith("\n"):
                    target.write("\n")
        for path, schema, rows in (
            (staged[1], concatemer_schema, concatemer_rows),
            (staged[2], dtr_schema, dtr_rows),
        ):
            with path.open("w", newline="") as handle:
                writer = csv.DictWriter(handle, fieldnames=schema, lineterminator="\n")
                writer.writeheader()
                writer.writerows(rows)

        if fasta_ids(staged[0]) != all_ids:
            raise ValueError("Combined corrected FASTA failed final ID/order validation")
        for path, expected_ids in ((staged[1], all_ids), (staged[2], all_ids)):
            if csv_rows(path)[2] != expected_ids:
                raise ValueError(f"Combined report failed final ID/order validation: {path}")
        for path in staged:
            if path.stat().st_size == 0:
                raise ValueError(f"Staged combined output is empty: {path}")
        for source, destination in zip(staged, destinations):
            os.replace(source, destination)
        staged = []
    finally:
        for path in staged:
            path.unlink(missing_ok=True)

if "snakemake" in globals():
    combine(snakemake.input, snakemake.output)
