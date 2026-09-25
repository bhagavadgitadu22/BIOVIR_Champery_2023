#!/usr/bin/env python3
"""Combine CheckM2, GTDB-Tk, and dRep results into one row per clustered MAG."""

import argparse
import csv
from collections import Counter
from pathlib import Path

FASTA_SUFFIXES = {".fa", ".fna", ".fasta"}

def mag_name(value):
    path = Path(str(value))
    return path.stem if path.suffix.lower() in FASTA_SUFFIXES else path.name

def read_checkm(path):
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        columns = list(reader.fieldnames or [])
        if "Name" not in columns:
            raise ValueError(f"No Name column in CheckM2 report {path}")
        rows = {}
        for row in reader:
            name = mag_name(row["Name"])
            if name in rows:
                raise ValueError(f"Duplicate MAG in CheckM2 report: {name}")
            rows[name] = row
    if not rows:
        raise ValueError(f"No MAGs found in CheckM2 report {path}")
    return rows, [column for column in columns if column != "Name"]

def read_taxonomy(paths):
    taxonomy = {}
    for path in paths:
        with open(path, newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            columns = set(reader.fieldnames or [])
            required = {"user_genome", "classification"}
            if not required.issubset(columns):
                raise ValueError(f"Missing GTDB-Tk columns in {path}: {sorted(required - columns)}")
            for row in reader:
                name = mag_name(row["user_genome"])
                classification = row["classification"] or "Unclassified"
                if name in taxonomy and taxonomy[name] != classification:
                    raise ValueError(f"Conflicting GTDB-Tk classifications for {name}")
                taxonomy[name] = classification
    return taxonomy

def read_qc(path):
    fields = ["Quality_level", "N50", "Intactness_score", "Pass_QC"]
    rows = {}
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"Name", *fields}
        missing = required - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"Missing QC columns in {path}: {sorted(missing)}")
        for row in reader:
            name = mag_name(row["Name"])
            if name in rows:
                raise ValueError(f"Duplicate MAG in QC report: {name}")
            rows[name] = {field: row[field] for field in fields}
    return rows, fields

def read_clusters(path):
    cluster_by_mag = {}
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle)
        columns = list(reader.fieldnames or [])
        if "genome" not in columns:
            raise ValueError(f"No genome column in dRep table {path}")
        if "secondary_cluster" in columns:
            cluster_column = "secondary_cluster"
        elif "primary_cluster" in columns:
            cluster_column = "primary_cluster"
        else:
            raise ValueError(f"No cluster column in dRep table {path}")
        for row in reader:
            name = mag_name(row["genome"])
            if name in cluster_by_mag:
                raise ValueError(f"Duplicate MAG in dRep table: {name}")
            cluster = row[cluster_column].strip()
            if not cluster:
                raise ValueError(f"Empty dRep cluster for MAG {name}")
            cluster_by_mag[name] = cluster
    if not cluster_by_mag:
        raise ValueError(f"No MAGs found in dRep table {path}")
    return cluster_by_mag

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--checkm", required=True)
    parser.add_argument("--gtdbtk-bac", required=True)
    parser.add_argument("--gtdbtk-arc", required=True)
    parser.add_argument("--qc-report", required=True)
    parser.add_argument("--clusters", required=True)
    parser.add_argument("--representatives", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    checkm, checkm_columns = read_checkm(args.checkm)
    taxonomy = read_taxonomy([args.gtdbtk_bac, args.gtdbtk_arc])
    qc, qc_columns = read_qc(args.qc_report)
    cluster_by_mag = read_clusters(args.clusters)
    cluster_sizes = Counter(cluster_by_mag.values())

    representative_names = {
        path.stem
        for path in Path(args.representatives).iterdir()
        if path.is_file() and path.suffix.lower() in FASTA_SUFFIXES
    }
    if not representative_names:
        raise ValueError(f"No dRep representative FASTAs found in {args.representatives}")
    representative_by_cluster = {}
    for name in representative_names:
        if name not in cluster_by_mag:
            raise ValueError(f"dRep representative {name!r} is absent from Cdb.csv")
        cluster = cluster_by_mag[name]
        if cluster in representative_by_cluster:
            raise ValueError(f"Multiple representatives found for dRep cluster {cluster}")
        representative_by_cluster[cluster] = name

    missing_checkm = set(cluster_by_mag) - set(checkm)
    if missing_checkm:
        preview = ", ".join(sorted(missing_checkm)[:5])
        raise ValueError(f"{len(missing_checkm)} clustered MAGs lack CheckM2 metadata ({preview})")
    missing_qc = set(cluster_by_mag) - set(qc)
    if missing_qc:
        preview = ", ".join(sorted(missing_qc)[:5])
        raise ValueError(f"{len(missing_qc)} clustered MAGs lack QC metadata ({preview})")
    missing_representatives = set(cluster_sizes) - set(representative_by_cluster)
    if missing_representatives:
        preview = ", ".join(sorted(missing_representatives)[:5])
        raise ValueError(f"{len(missing_representatives)} dRep clusters lack a representative ({preview})")

    output_columns = [
        "MAG name",
        *checkm_columns,
        "GTDB-Tk taxonomy",
        *qc_columns,
        "dRep cluster",
        "Cluster representative",
        "Cluster size",
    ]
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=output_columns, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for name in sorted(cluster_by_mag):
            checkm_row = checkm[name]
            cluster = cluster_by_mag[name]
            writer.writerow({
                "MAG name": name,
                **{column: checkm_row[column] for column in checkm_columns},
                "GTDB-Tk taxonomy": taxonomy.get(name, "Unclassified"),
                **qc[name],
                "dRep cluster": cluster,
                "Cluster representative": representative_by_cluster[cluster],
                "Cluster size": cluster_sizes[cluster],
            })

if __name__ == "__main__":
    main()
