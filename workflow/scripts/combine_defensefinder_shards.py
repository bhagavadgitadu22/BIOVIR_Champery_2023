"""Validate and combine DefenseFinder outputs from protein shards."""

import csv
import os
import tempfile
from pathlib import Path

def stage_combined(paths, destination):
    paths = [Path(str(path)) for path in paths]
    if not paths:
        raise ValueError("No DefenseFinder shard outputs were provided")
    destination = Path(str(destination))
    destination.parent.mkdir(parents=True, exist_ok=True)
    staged_handle = tempfile.NamedTemporaryFile(
        "w", newline="", delete=False, dir=destination.parent,
        prefix=f".{destination.name}.", suffix=".tmp",
    )
    staged = Path(staged_handle.name)
    try:
        expected = None
        shard_by_system = {}
        with staged_handle:
            writer = None
            for path in paths:
                chunk = path.parent.name
                with path.open(newline="") as source:
                    reader = csv.DictReader(source, delimiter="\t")
                    columns = tuple(reader.fieldnames or ())
                    if not columns:
                        raise ValueError(f"DefenseFinder result has no header: {path}")
                    if expected is None:
                        expected = columns
                        writer = csv.DictWriter(
                            staged_handle, fieldnames=expected,
                            delimiter="\t", lineterminator="\n",
                        )
                        writer.writeheader()
                    elif columns != expected:
                        raise ValueError(
                            f"DefenseFinder schema mismatch in {path}: expected {expected}, found {columns}"
                        )
                    for row in reader:
                        system_id = row.get("sys_id", "")
                        if system_id:
                            previous_shard = shard_by_system.setdefault(system_id, chunk)
                            if previous_shard != chunk:
                                raise ValueError(
                                    f"DefenseFinder sys_id {system_id!r} occurs in shards "
                                    f"{previous_shard} and {chunk}"
                                )
                        writer.writerow(row)
        if staged.stat().st_size == 0:
            raise ValueError(f"Combined DefenseFinder output is empty: {staged}")
        return staged
    except Exception:
        staged.unlink(missing_ok=True)
        raise

def combine(paths, destination):
    destination = Path(str(destination))
    staged = stage_combined(paths, destination)
    try:
        os.replace(staged, destination)
        staged = None
    finally:
        if staged is not None:
            staged.unlink(missing_ok=True)

def combine_output_set(inputs, outputs):
    destinations = (Path(str(outputs.systems)), Path(str(outputs.genes)))
    staged = []
    try:
        staged.append(stage_combined(inputs.systems, destinations[0]))
        staged.append(stage_combined(inputs.genes, destinations[1]))
        for source, destination in zip(staged, destinations):
            os.replace(source, destination)
        staged = []
    finally:
        for path in staged:
            path.unlink(missing_ok=True)

if "snakemake" in globals():
    combine_output_set(snakemake.input, snakemake.output)
