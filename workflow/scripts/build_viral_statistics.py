#!/usr/bin/env python3
"""Combine viral quality, taxonomy, correction, and clustering statistics."""

import argparse
import csv
import math
import re
from pathlib import Path

DMC_CLASSES = ("Eukaryote", "EukaryoteVirus", "Plasmid", "Prokaryote", "ProkaryoteVirus")
COLUMNS = [
    "vOTU name", "Contig length (bp)", 
    "DeepMicroClass source contig", "Eukaryote", "EukaryoteVirus", "Plasmid", "Prokaryote", "ProkaryoteVirus",
    "CheckV gene count", "CheckV viral genes", "CheckV host genes",
    "CheckV quality", "MIUVIG quality", "CheckV completeness", "CheckV completeness_method", 
    "geNomad provirus", "geNomad taxonomy", "geNomad taxonomic markers",
    "Contig length post correction (bp)", "Concatemer correction (bp)",
    "DTR correction (bp)", "Cluster representative", "Cluster size",
]

def value(row, *names, default="NA"):
    for name in names:
        if name in row and row[name] not in (None, ""):
            return row[name]
    return default

def keyed_table(path, *key_names):
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return {value(row, *key_names): row for row in reader}

def taxonomy_markers(row):
    # geNomad omits sequences with no taxonomically informative markers.
    # An existing row without the count is an incompatible/incomplete report.
    if not row:
        return 0
    count = int(row["n_genes_with_taxonomy"])
    if count < 0:
        raise ValueError("Negative geNomad taxonomic marker count")
    return count

def correction_data(paths):
    removed = {}
    corrected_lengths = {}
    for path in paths:
        with open(path, newline="") as handle:
            for row in csv.DictReader(handle):
                contig = value(row, "contig_id")
                if contig == "NA":
                    continue
                if value(row, "status") == "corrected":
                    bp = int(row["original_length"]) - int(row["corrected_length"])
                else:
                    bp = 0
                if contig in removed and removed[contig] != bp:
                    raise ValueError(f"Conflicting correction values for {contig}")
                removed[contig] = bp
                corrected_length = int(row["corrected_length"])
                if contig in corrected_lengths and corrected_lengths[contig] != corrected_length:
                    raise ValueError(f"Conflicting corrected lengths for {contig}")
                corrected_lengths[contig] = corrected_length
    return removed, corrected_lengths

def clusters(path):
    result = {}
    with open(path) as handle:
        for line in handle:
            if not line.strip():
                continue
            representative, members_text = line.rstrip("\n").split("\t", 1)
            members = [member for member in members_text.split(",") if member]
            for member in members:
                if member in result:
                    raise ValueError(f"Contig occurs in multiple clusters: {member}")
                result[member] = (representative, len(members))
    return result

def deepmicroclass_tables(paths):
    result = {}
    for path in paths:
        with open(path, newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            if not {"Sequence Name", *DMC_CLASSES}.issubset(reader.fieldnames or []):
                raise ValueError(f"Missing DeepMicroClass columns in {path}")
            for row in reader:
                name = row["Sequence Name"].split()[0]
                if name in result:
                    raise ValueError(f"Duplicate DeepMicroClass contig: {name}")
                if any(not math.isfinite(float(row[c])) or float(row[c]) < 0 for c in DMC_CLASSES):
                    raise ValueError(f"Invalid DeepMicroClass scores: {name}")
                result[name] = row
    return result

def deepmicroclass_scores(contig, predictions):
    # geNomad extracted proviruses inherit the parent assembly contig's scores.
    source = contig if contig in predictions else re.sub(r"\|provirus_\d+_\d+$", "", contig)
    scores = predictions.get(source, {})
    return {"DeepMicroClass source contig": source if scores else "NA",
            **{c: scores.get(c, "NA") for c in DMC_CLASSES}}

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--checkv", required=True)
    parser.add_argument("--genomad-summary", required=True)
    parser.add_argument("--genomad-taxonomy", required=True)
    parser.add_argument("--concatemer-report", required=True)
    parser.add_argument("--dtr-report", required=True)
    parser.add_argument("--clusters", required=True)
    parser.add_argument("--deepmicroclass", nargs="*", default=[])
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    predictions = deepmicroclass_tables(args.deepmicroclass)
    checkv = keyed_table(args.checkv, "contig_id")
    summary = keyed_table(args.genomad_summary, "seq_name", "contig_id")
    taxonomy = keyed_table(args.genomad_taxonomy, "seq_name", "contig_id")
    concatemer, _ = correction_data([args.concatemer_report])
    dtr, corrected_lengths = correction_data([args.dtr_report])
    cluster = clusters(args.clusters)

    missing_clusters = set(checkv) - set(cluster)
    if missing_clusters:
        preview = ", ".join(sorted(missing_clusters)[:5])
        raise ValueError(f"{len(missing_clusters)} CheckV contigs lack a cluster ({preview})")

    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    with open(args.output, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for contig, cv in checkv.items():
            gs = summary.get(contig, {})
            gt = taxonomy.get(contig, {})
            representative, size = cluster[contig]
            coordinates = value(gs, "coordinates", default="NA")
            genomad_provirus = value(gs, "provirus", "is_provirus", default="NA")
            if genomad_provirus == "NA" and (re.search(r"\|provirus_\d+_\d+$", contig) or coordinates not in ("NA", "N/A", "-", ".")):
                genomad_provirus = "Yes"
            elif genomad_provirus == "NA" and gs:
                genomad_provirus = "No"
            row = {
                "vOTU name": contig,
                "Contig length (bp)": value(cv, "contig_length", "length")
            }
            row.update(deepmicroclass_scores(contig, predictions))
            row.update({
                "geNomad provirus": genomad_provirus,
                "geNomad taxonomy": value(gt, "lineage", "taxonomy", default=value(gs, "taxonomy")),
                "geNomad taxonomic markers": taxonomy_markers(gt),
                "CheckV gene count": value(cv, "gene_count"),
                "CheckV viral genes": value(cv, "viral_genes"),
                "CheckV host genes": value(cv, "host_genes"),
                "CheckV quality": value(cv, "checkv_quality"),
                "MIUVIG quality": value(cv, "miuvig_quality"),
                "CheckV completeness": value(cv, "completeness"),
                "CheckV completeness_method": value(cv, "completeness_method"),
                "Contig length post correction (bp)": corrected_lengths.get(contig, "NA"),
                "Concatemer correction (bp)": concatemer.get(contig, 0),
                "DTR correction (bp)": dtr.get(contig, 0),
                "Cluster representative": representative,
                "Cluster size": size,
            })
            writer.writerow(row)

if __name__ == "__main__":
    main()
