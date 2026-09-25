#!/usr/bin/env python3
"""Combine candidate selection audits and inventory the selected FASTAs."""
import argparse
from pathlib import Path
from extract_eukaryotic_candidates import read_table, write_table, unique_rows, SELECTION_FIELDS

def inventory(args):
    all_rows = unique_rows(row for path in args.reports for row in read_table(path))
    ordered = [all_rows[name] for name in sorted(all_rows)]
    candidates = [row for row in ordered if row["Candidate"] == "True"]
    for row in candidates:
        if not Path(row["FASTA"]).is_file():
            raise FileNotFoundError(row["FASTA"])
    write_table(args.inventory, SELECTION_FIELDS, candidates)
    write_table(args.report, SELECTION_FIELDS, ordered)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reports", nargs="*", default=[])
    for key in ("inventory", "report"):
        parser.add_argument("--" + key, required=True)
    inventory(parser.parse_args())


if __name__ == "__main__":
    main()
