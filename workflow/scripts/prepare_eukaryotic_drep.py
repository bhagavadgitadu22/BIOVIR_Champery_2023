#!/usr/bin/env python3
"""Read native EukCC results, apply quality thresholds, and prepare dRep inputs."""
import argparse
import math
from pathlib import Path
import shutil
from extract_eukaryotic_candidates import (SELECTION_FIELDS, read_table, write_table,
    unique_rows, fasta_lengths, empty_output_directory)

QUALITY_FIELDS = ["Name", "Completeness", "Contamination", "EukCC_lineage", "EukCC_status"]
QC_FIELDS = SELECTION_FIELDS + QUALITY_FIELDS[1:] + ["N50", "Intactness_score", "Pass_QC"]
def read_eukcc(work):
    work = Path(work)
    name = work.parent.name
    code = int((work / "exit_code.txt").read_text().strip())
    status = {0: "Assessed", 201: "No_marker_set", 204: "No_proteins"}[code]
    quality = dict.fromkeys(QUALITY_FIELDS, "")
    quality.update(Name=name, EukCC_status=status)
    if code:
        return quality
    result_files = [p for p in (work / "eukcc.tsv", work / "eukcc.csv") if p.is_file()]
    if len(result_files) != 1:
        raise ValueError(f"Expected one EukCC result table in {work}")
    with result_files[0].open() as handle:
        delimiter = "\t" if "\t" in handle.readline() else ","
    rows = read_table(result_files[0], delimiter)
    if len(rows) != 1 or Path(rows[0]["fasta"]).stem != name:
        raise ValueError(f"EukCC result does not match candidate {name}")
    row = rows[0]
    quality.update(Completeness=float(row["completeness"]), Contamination=float(row["contamination"]),
                   EukCC_lineage=row.get("ncbi_lng", ""))
    return quality

def prepare(args):
    candidates = unique_rows(read_table(args.inventory))
    estimates = unique_rows(read_eukcc(path) for path in args.results)
    if candidates.keys() != estimates.keys():
        raise ValueError("Candidate inventory and EukCC result names differ")
    rows, genome_info = [], []
    destination = empty_output_directory(args.bins)
    for name in sorted(candidates):
        row = dict(candidates[name], **{k: v for k, v in estimates[name].items() if k != "Name"})
        lengths = sorted(fasta_lengths(row["FASTA"]).values(), reverse=True)
        total = sum(lengths)
        cumulative = 0
        for n50 in lengths:
            cumulative += n50
            if cumulative >= total / 2:
                break
        passed, score = False, ""
        if row["EukCC_status"] == "Assessed":
            comp, cont = float(row["Completeness"]), float(row["Contamination"])
            if not all(math.isfinite(x) and x >= 0 for x in (comp, cont)) or comp > 100:
                raise ValueError(f"Invalid quality values for {name}")
            passed = comp >= args.completeness and cont < args.contamination
            score = f"{comp - 5 * cont + 0.5 * math.log10(n50):.6f}"
            if passed:
                shutil.copy2(row["FASTA"], destination / f"{name}.fa")
                genome_info.append({"genome": f"{name}.fa", "completeness": comp, "contamination": cont})
        row.update(N50=n50, Intactness_score=score, Pass_QC=str(passed))
        rows.append(row)
    write_table(args.report, QC_FIELDS, rows)
    write_table(args.genome_info, ["genome", "completeness", "contamination"], genome_info, ",")

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("inventory", "bins", "report", "genome-info"):
        parser.add_argument("--" + key, required=True)
    parser.add_argument("--results", nargs="*", default=[])
    for key in ("completeness", "contamination"):
        parser.add_argument("--" + key, type=float, required=True)
    prepare(parser.parse_args())


if __name__ == "__main__":
    main()
