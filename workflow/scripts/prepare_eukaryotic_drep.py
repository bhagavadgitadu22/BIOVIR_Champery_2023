#!/usr/bin/env python3
"""Collect per-assembly EukCC results and prepare unfiltered dRep inputs."""
import argparse
import math
from pathlib import Path
import shutil
import sys
from extract_eukaryotic_candidates import (SELECTION_FIELDS, read_table, write_table,
    unique_rows, fastas, fasta_lengths, empty_output_directory)

QUALITY_FIELDS = ["Name", "Completeness", "Contamination", "EukCC_lineage", "EukCC_status"]
QC_FIELDS = SELECTION_FIELDS + QUALITY_FIELDS[1:] + ["N50", "Intactness_score", "Pass_QC"]

def mag_name(value):
    path = Path(value)
    return path.stem if path.suffix.lower() in {".fa", ".fna", ".fasta"} else path.name

def read_eukcc(work):
    """Read folder-mode quality tables and explicit missing-marker results."""
    work = Path(work)
    result_files = [p for p in (work / "eukcc.tsv", work / "eukcc.csv") if p.is_file()]
    if len(result_files) != 1:
        raise ValueError(f"Expected one EukCC result table in {work}")
    estimates = []
    for path, status in [(result_files[0], "Assessed"), (work / "bad_quality.csv", "Low_marker_support")]:
        if not path.is_file():
            continue
        with path.open() as handle:
            header = handle.readline().strip()
        delimiter = "\t" if "\t" in header else ","
        columns = header.split(delimiter)
        name_column = "bin" if "bin" in columns else "fasta"
        if not {name_column, "completeness", "contamination"} <= set(columns):
            raise ValueError(f"Invalid EukCC report columns in {path}")
        for row in read_table(path, delimiter):
            name = mag_name(row[name_column])
            quality = dict.fromkeys(QUALITY_FIELDS, "")
            quality.update(Name=name, EukCC_status=status, EukCC_lineage=row.get("ncbi_lng", ""))
            values = [row[k].strip() for k in ("completeness", "contamination")]
            if all(v.lower() in {"", "na", "none"} for v in values):
                quality["EukCC_status"] = "Not_assessed"
            else:
                comp, cont = map(float, values)
                if not all(math.isfinite(x) and x >= 0 for x in (comp, cont)) or comp > 100:
                    raise ValueError(f"Invalid quality values for {name}")
                quality.update(Completeness=comp, Contamination=cont)
            estimates.append(quality)
    missing = work / "missing_marker_genes.txt"
    if missing.is_file():
        names = [line.strip() for line in missing.read_text().splitlines() if line.strip()]
        # EukCC may include a column header; also support older headerless lists.
        if names and names[0] == "bin":
            names = names[1:]
        for name in names:
            quality = dict.fromkeys(QUALITY_FIELDS, "")
            quality.update(Name=mag_name(name), EukCC_status="No_marker_set")
            estimates.append(quality)
    return unique_rows(estimates)

def prepare(args):
    if not len(args.assemblies) == len(args.selections) == len(args.candidate_bins) == len(args.results):
        raise ValueError("Expected one selection, bin directory and EukCC directory per assembly")
    candidates, estimates = {}, {}
    summary, mismatches = [], []
    for assembly, selection, bins, work in zip(args.assemblies, args.selections, args.candidate_bins, args.results):
        selected = unique_rows(row for row in read_table(selection) if row["Candidate"] == "True")
        if any(row["Assembly"] != assembly for row in selected.values()):
            raise ValueError(f"Selection assembly mismatch: {assembly}")
        paths = fastas(bins)
        files = {p.stem: p for p in paths}
        if len(files) != len(paths):
            raise ValueError(f"Duplicate candidate FASTA names for {assembly}")
        if selected.keys() != files.keys():
            raise ValueError(f"Candidate selection and FASTAs differ for {assembly}")
        quality = read_eukcc(work)
        missing = selected.keys() - quality.keys()
        unexpected = quality.keys() - selected.keys()
        summary.append((assembly, len(selected), len(selected.keys() & quality.keys()),
                        len(missing), len(unexpected)))
        if unexpected:
            mismatches.append(assembly)
        # Folder mode can omit bins without an estimate, including bins with
        # some marker genes or no predicted proteins. Keep their quality unknown.
        for name in missing:
            quality[name] = dict.fromkeys(QUALITY_FIELDS, "")
            quality[name].update(Name=name, EukCC_status="Missing_result")
        for name, row in selected.items():
            if name in candidates:
                raise ValueError(f"Duplicate MAG name: {name}")
            row["FASTA"] = str(files[name].resolve())
            candidates[name] = row
        estimates.update(quality)
    print("EukCC result summary (Missing_bins = candidates absent from all EukCC reports):")
    print("Assembly\tCandidate_bins\tReported_bins\tMissing_bins\tUnexpected_bins")
    for counts in summary:
        print("\t".join(map(str, counts)))
    # Flush the summary before a traceback when stdout and stderr share a log.
    sys.stdout.flush()
    if mismatches:
        raise ValueError("Candidate selection and EukCC result names differ for " + ", ".join(mismatches))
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
            passed = comp >= args.completeness and cont <= args.contamination
            score = f"{comp - 5 * cont + 0.5 * math.log10(n50):.6f}"
            # dRep applies the thresholds; retain every assessed genome here.
            shutil.copy2(row["FASTA"], destination / f"{name}.fa")
            genome_info.append({"genome": f"{name}.fa", "completeness": comp, "contamination": cont})
        row.update(N50=n50, Intactness_score=score, Pass_QC=str(passed))
        rows.append(row)
    write_table(args.report, QC_FIELDS, rows)
    write_table(args.genome_info, ["genome", "completeness", "contamination"], genome_info, ",")

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("bins", "report", "genome-info"):
        parser.add_argument("--" + key, required=True)
    for key in ("assemblies", "selections", "candidate-bins", "results"):
        parser.add_argument("--" + key, nargs="*", default=[])
    for key in ("completeness", "contamination"):
        parser.add_argument("--" + key, type=float, required=True)
    prepare(parser.parse_args())

if __name__ == "__main__":
    main()
