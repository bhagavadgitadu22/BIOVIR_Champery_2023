#!/usr/bin/env python3
"""Join each selected bin's contigs with N gaps, retaining native coordinates."""
import argparse
from pathlib import Path
from collect_viral_bins import selected_rows, read_fasta, empty_output_directory, write_table

INVENTORY_FIELDS = [
    "Name", "Merged_FASTA", "Native_length_bp", "Merged_length_bp", "Native_N_bases",
    "Inserted_N_bases", "Separator_length_bp", "Contig_N50_bp", "GC_fraction_ACGT",
]
LAYOUT_FIELDS = ["Name", "Contig_ID", "Contig_order", "Start_1based", "End_1based", "Length_bp", "Gap_after_bp"]


def merge(args):
    if args.separator_length < 1:
        raise ValueError("The N separator must contain at least one base")
    _, rows = selected_rows(args.report)
    destination = empty_output_directory(args.bins)
    combined = Path(args.fasta)
    combined.parent.mkdir(parents=True, exist_ok=True)
    inventory, layout = [], []
    with combined.open("w") as all_fasta:
        for row in rows:
            records = read_fasta(row["Native_FASTA"])
            lengths = [len(sequence) for _, sequence in records]
            if len(records) != int(row["Contig_count"]) or sum(lengths) != int(row["Total_length"]):
                raise ValueError(f"Selected-bin count/length mismatch for {row['Name']}")
            name = row["Name"]
            sequence = ("N" * args.separator_length).join(sequence for _, sequence in records)
            text = f">{name}\n" + "".join(sequence[i:i + 80] + "\n" for i in range(0, len(sequence), 80))
            merged = destination / f"{name}.fa"
            merged.write_text(text)
            all_fasta.write(text)
            offset = 1
            for index, (contig, native_sequence) in enumerate(records):
                gap = args.separator_length if index < len(records) - 1 else 0
                layout.append(dict(zip(LAYOUT_FIELDS, [
                    name, contig, index + 1, offset, offset + len(native_sequence) - 1, len(native_sequence), gap,
                ])))
                offset += len(native_sequence) + gap
            cumulative, n50 = 0, 0
            for n50 in sorted(lengths, reverse=True):
                cumulative += n50
                if cumulative >= sum(lengths) / 2:
                    break
            native = "".join(s for _, s in records).upper()
            canonical = sum(native.count(base) for base in "ACGT")
            inventory.append(dict(zip(INVENTORY_FIELDS, [
                name, str(merged.resolve()), len(native), len(sequence), native.count("N"),
                args.separator_length * (len(records) - 1), args.separator_length, n50,
                f"{(native.count('G') + native.count('C')) / canonical:.12g}" if canonical else "NA",
            ])))
    write_table(args.inventory, INVENTORY_FIELDS, inventory)
    write_table(args.layout, LAYOUT_FIELDS, layout)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("report", "bins", "fasta", "inventory", "layout"):
        parser.add_argument("--" + key, required=True)
    parser.add_argument("--separator-length", type=int, required=True)
    merge(parser.parse_args())


if __name__ == "__main__":
    main()
