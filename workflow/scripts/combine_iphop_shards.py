"""Combine iPHoP prediction CSVs, retaining one header and validating schemas."""

import csv
import os
import tempfile
from pathlib import Path


def stage_combined(paths, destination):
    destination = Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    handle = tempfile.NamedTemporaryFile("w", newline="", delete=False, dir=destination.parent)
    staged = Path(handle.name)
    try:
        with handle:
            writer = csv.writer(handle, lineterminator="\n")
            expected = None
            for path in paths:
                with open(path, newline="") as source:
                    reader = csv.reader(source)
                    header = next(reader, None)
                    if not header or not any(header):
                        raise ValueError(f"iPHoP result has no header: {path}")
                    if expected is None:
                        expected = header
                        writer.writerow(header)
                    elif header != expected:
                        raise ValueError(f"iPHoP schema mismatch in {path}")
                    for row in reader:
                        if not row:
                            continue
                        if len(row) != len(expected):
                            raise ValueError(f"Malformed iPHoP prediction in {path}: {row}")
                        writer.writerow(row)
            if expected is None:
                raise ValueError("No iPHoP shard outputs were provided")
        return staged
    except Exception:
        staged.unlink(missing_ok=True)
        raise


def combine(inputs, outputs):
    staged = []
    try:
        for level in ("genus", "genome"):
            destination = Path(str(getattr(outputs, level)))
            staged.append((stage_combined(getattr(inputs, level), destination), destination))
        for source, destination in staged:
            os.replace(source, destination)
    finally:
        for source, _ in staged:
            source.unlink(missing_ok=True)


if "snakemake" in globals():
    combine(snakemake.input, snakemake.output)
