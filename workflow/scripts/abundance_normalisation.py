#!/usr/bin/env python3
"""Normalise every sample column in an abundance matrix by its USCG value."""

import argparse
import csv
import math
import re
from pathlib import Path

MAPPING_SUFFIX = re.compile(r"_mapping_for_coverage_(?:bins|viruses)$")

def sample_name(column):
    """Convert a theBIGbam BAM-derived column name back to the workflow sample."""
    name = Path(column).name
    if name.endswith(".bam"):
        name = name[:-4]
    return MAPPING_SUFFIX.sub("", name)

def read_factors(path, statistic):
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        columns = set(reader.fieldnames or [])
        required = {"Sample", statistic}
        if not required.issubset(columns):
            raise ValueError(f"Missing columns in {path}: {sorted(required - columns)}")
        factors = {}
        for row in reader:
            sample = row["Sample"].strip()
            if sample in factors:
                raise ValueError(f"Duplicate USCG summary row for sample {sample!r}")
            raw_factor = row[statistic].strip()
            if raw_factor in {"NA", "NaN", "nan"}:
                factors[sample] = None
                continue
            factor = float(raw_factor)
            if factor == 0:
                factors[sample] = None
                continue
            if factor < 0 or not math.isfinite(factor):
                raise ValueError(
                    f"USCG normalisation factor must be positive for {sample!r}; got {factor}"
                )
            factors[sample] = factor
    if not factors:
        raise ValueError(f"No USCG normalisation factors found in {path}")
    return factors

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--abundance", required=True)
    parser.add_argument("--uscg", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--statistic", default="MedianUSCG")
    args = parser.parse_args()

    factors = read_factors(args.uscg, args.statistic)
    with open(args.abundance, newline="") as source:
        reader = csv.reader(source, delimiter="\t")
        try:
            header = next(reader)
        except StopIteration as exc:
            raise ValueError(f"Empty abundance table: {args.abundance}") from exc
        if len(header) < 2:
            raise ValueError(f"Abundance table has no sample columns: {args.abundance}")

        samples = [sample_name(column) for column in header[1:]]
        missing = [sample for sample in samples if sample not in factors]
        if missing:
            raise ValueError("No USCG factor for abundance sample(s): " + ", ".join(missing))

        output = Path(args.output)
        output.parent.mkdir(parents=True, exist_ok=True)
        with output.open("w", newline="") as target:
            writer = csv.writer(target, delimiter="\t", lineterminator="\n")
            writer.writerow(header)
            for line_number, row in enumerate(reader, start=2):
                if len(row) != len(header):
                    raise ValueError(
                        f"Line {line_number} of {args.abundance} has {len(row)} fields; "
                        f"expected {len(header)}"
                    )
                normalised = [row[0]]
                for raw_value, sample in zip(row[1:], samples):
                    if factors[sample] is None:
                        normalised.append("NA")
                    elif raw_value.strip() in {"", "NA", "NaN", "nan"}:
                        normalised.append(raw_value)
                    else:
                        normalised.append(str(float(raw_value) / factors[sample]))
                writer.writerow(normalised)

if __name__ == "__main__":
    main()
