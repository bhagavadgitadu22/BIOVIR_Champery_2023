#!/usr/bin/env python3
"""Combine CheckM2, GTDB-Tk, and dRep results into one row per clustered MAG."""

import argparse
import csv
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
    parser.add_argument("--report", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    with open(args.report, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = list(reader.fieldnames or [])
        required = {"Name", "Taxonomy", "dRep_cluster", "Representation", "Cluster_representative", "Cluster_size"}
        if not required.issubset(fields):
            raise ValueError(f"Missing final MAG report columns: {sorted(required - set(fields))}")
        rows = [row for row in reader if row["Representation"] in {"Representative", "Cluster_member"}]
    renamed = {"Name": "MAG name", "Taxonomy": "GTDB-Tk taxonomy", "dRep_cluster": "dRep cluster",
               "Cluster_representative": "Cluster representative", "Cluster_size": "Cluster size"}
    fields = [field for field in fields if field != "Representation"]
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=[renamed.get(f, f) for f in fields], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({renamed.get(f, f): row[f] for f in fields})


if __name__ == "__main__":
    main()
