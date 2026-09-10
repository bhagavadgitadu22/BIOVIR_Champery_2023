"""Combine TSV files once, validating that their schemas are identical."""

import csv
import os
import tempfile
from pathlib import Path

destination = Path(str(snakemake.output[0]))
destination.parent.mkdir(parents=True, exist_ok=True)
temporary = tempfile.NamedTemporaryFile(
    "w", newline="", delete=False, dir=destination.parent, prefix=f".{destination.name}."
)
try:
    with temporary:
        writer = None
        expected = None
        for source_name in snakemake.input:
            with Path(str(source_name)).open(newline="") as source:
                reader = csv.DictReader(source, delimiter="\t")
                columns = tuple(reader.fieldnames or ())
                if not columns:
                    raise ValueError(f"TSV has no header: {source_name}")
                if expected is None:
                    expected = columns
                    writer = csv.DictWriter(
                        temporary, fieldnames=expected, delimiter="\t", lineterminator="\n"
                    )
                    writer.writeheader()
                elif columns != expected:
                    raise ValueError(
                        f"TSV schema differs in {source_name}: expected {expected}, found {columns}"
                    )
                writer.writerows(reader)
        if writer is None:
            raise ValueError("No TSV inputs were provided")
    os.replace(temporary.name, destination)
except Exception:
    Path(temporary.name).unlink(missing_ok=True)
    raise
