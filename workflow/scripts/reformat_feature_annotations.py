#!/usr/bin/env python3
"""Convert a delimited protein annotation table for theBIGbam enrichment."""

import argparse
import csv
from pathlib import Path


ID_COLUMNS = (
    "locus_tag",
    "hit_id",
    "protein_id",
    "protein",
    "gene_id",
    "gene",
    "query",
    "sequence_id",
    "seq_id",
    "name",
    "id",
    "",
    "Unnamed: 0",
)


def delimiter_for(path):
    with open(path, newline="") as handle:
        sample = handle.read(8192)
    try:
        return csv.Sniffer().sniff(sample, delimiters=",\t").delimiter
    except csv.Error:
        return "\t" if Path(path).suffix.lower() in {".tsv", ".tab"} else ","


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument(
        "--id-column",
        help="Column containing the Pharokka/Bakta protein ID (auto-detected by default)",
    )
    args = parser.parse_args()

    with open(args.input, newline="") as source:
        reader = csv.DictReader(source, delimiter=delimiter_for(args.input))
        columns = list(reader.fieldnames or [])
        if not columns:
            raise ValueError(f"No header found in {args.input}")

        if args.id_column:
            id_column = args.id_column
            if id_column not in columns:
                raise ValueError(
                    f"ID column {id_column!r} is absent from {args.input}; found {columns}"
                )
        else:
            columns_by_lowercase = {name.lower(): name for name in columns}
            id_column = next(
                (
                    columns_by_lowercase[name.lower()]
                    for name in ID_COLUMNS
                    if name.lower() in columns_by_lowercase
                ),
                None,
            )
            if id_column is None:
                raise ValueError(
                    f"Could not identify a protein ID column in {args.input}; found {columns}"
                )

        output_columns = [
            "feature_type",
            "locus_tag",
            *(
                column
                for column in columns
                if column != id_column and column != "feature_type"
            ),
        ]
        output = Path(args.output)
        output.parent.mkdir(parents=True, exist_ok=True)
        with output.open("w", newline="") as target:
            writer = csv.DictWriter(
                target, fieldnames=output_columns, lineterminator="\n"
            )
            writer.writeheader()
            for row in reader:
                locus_tag = (row.get(id_column) or "").strip()
                if not locus_tag:
                    continue
                writer.writerow({
                    "feature_type": "CDS",
                    "locus_tag": locus_tag,
                    **{
                        column: row.get(column, "")
                        for column in columns
                        if column != id_column and column != "feature_type"
                    },
                })


if __name__ == "__main__":
    main()
