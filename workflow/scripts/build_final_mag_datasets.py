"""Build the single all-candidate MAG report and representative FASTA dataset."""
from pathlib import Path
from collections import Counter
import argparse
import csv
import math
import shutil

from extract_eukaryotic_candidates import (
    FASTA_SUFFIXES, empty_output_directory, fastas, read_table, unique_rows, write_table,
)
from prepare_eukaryotic_drep import QC_FIELDS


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

def read_clusters(path, eukaryotic):
    cluster_by_mag = {}
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle)
        columns = list(reader.fieldnames or [])
        if "genome" not in columns:
            raise ValueError(f"No genome column in dRep table {path}")
        if "secondary_cluster" in columns:
            cluster_column = "secondary_cluster"
        elif not eukaryotic and "primary_cluster" in columns:
            cluster_column = "primary_cluster"
        else:
            raise ValueError(f"No cluster column in dRep table {path}")
        for row in reader:
            name = Path(row["genome"]).stem if eukaryotic else mag_name(row["genome"])
            if name in cluster_by_mag:
                raise ValueError(f"Duplicate MAG in dRep table: {name}")
            cluster = row[cluster_column]
            if not eukaryotic:
                cluster = cluster.strip()
            if not cluster:
                raise ValueError(f"Empty dRep cluster for MAG {name}")
            cluster_by_mag[name] = cluster
    if not cluster_by_mag and not eukaryotic:
        raise ValueError(f"No MAGs found in dRep table {path}")
    return cluster_by_mag

def fasta_n50(path):
    lengths = []
    current = 0
    with path.open() as handle:
        for line in handle:
            if line.startswith(">"):
                if current:
                    lengths.append(current)
                current = 0
            else:
                current += len(line.strip())
    if current:
        lengths.append(current)
    if not lengths:
        raise ValueError(f"No sequences found in {path}")
    halfway = sum(lengths) / 2
    cumulative = 0
    for length in sorted(lengths, reverse=True):
        cumulative += length
        if cumulative >= halfway:
            return length
    raise AssertionError("Unable to calculate N50")


def read_prokaryotic_qc(args):
    checkm, fields = read_checkm(args.qc_report)
    for name, row in checkm.items():
        source = args.all_bins / f"{name}.fa"
        if not source.is_file():
            raise FileNotFoundError(f"MAG FASTA not found: {source}")
        completeness = float(row["Completeness"])
        contamination = float(row["Contamination"])
        n50 = fasta_n50(source)
        quality = "LQ"
        if completeness >= 90 and contamination < 5:
            quality = "NC"
        elif completeness >= 50 and contamination < 10:
            quality = "MQ"
        row.update(
            Name=name, Quality_level=quality, N50=n50,
            Intactness_score=f"{completeness - 5 * contamination + .5 * math.log10(n50):.6f}",
            Pass_QC=str(completeness >= args.completeness and contamination <= args.contamination),
        )
    columns = ["Name", *fields, "Quality_level", "N50", "Intactness_score", "Pass_QC",
               "dRep_cluster", "Representation", "Cluster_representative", "Cluster_size"]
    return checkm, list(dict.fromkeys(columns))


def read_eukaryotic_qc(path):
    columns = QC_FIELDS + ["dRep_cluster", "Cluster_representative", "Cluster_size", "Representation"]
    return unique_rows(read_table(path)), columns


def validate_clusters(qc, clusters, representatives, eukaryotic):
    if eukaryotic:
        for name in clusters:
            if name not in qc or qc[name]["Pass_QC"] != "True":
                raise ValueError(f"Clustered MAG did not pass EukCC QC: {name}")
    elif not representatives:
        raise ValueError("No dRep representatives found")
    elif set(clusters) - set(qc):
        raise ValueError("Clustered MAGs absent from CheckM2 report")
    representative_by_cluster = {}
    for name in sorted(representatives):
        if name not in clusters:
            raise ValueError(f"Representative absent from dRep clusters: {name}")
        cluster = clusters[name]
        if cluster in representative_by_cluster:
            raise ValueError(f"Multiple representatives in cluster {cluster}")
        representative_by_cluster[cluster] = name
    if set(clusters.values()) != set(representative_by_cluster):
        raise ValueError("Some dRep clusters lack representatives")
    return representative_by_cluster


def finalize(args):
    eukaryotic = args.domain == "eukaryotic"
    if eukaryotic:
        qc, columns = read_eukaryotic_qc(args.qc_report)
    else:
        qc, columns = read_prokaryotic_qc(args)

    clusters = read_clusters(args.drep / "data_tables/Cdb.csv", eukaryotic)
    winners = {p.stem: p for p in fastas(args.drep / "dereplicated_genomes")}
    by_cluster = validate_clusters(qc, clusters, winners, eukaryotic)
    sizes = Counter(clusters.values())
    rows = []
    for name, row in sorted(qc.items()):
        cluster = clusters.get(name, "")
        if name in winners:
            status = "Representative"
        elif cluster:
            status = "Cluster_member"
        elif eukaryotic and row["EukCC_status"] != "Assessed":
            status = "Filtered_by_EukCC"
        else:
            status = "Filtered_by_dRep"
        rows.append(dict(row, dRep_cluster=cluster, Representation=status,
                         Cluster_representative=by_cluster.get(cluster, ""),
                         Cluster_size=sizes.get(cluster, "")))

    write_table(args.final_report, columns, rows)
    destination = empty_output_directory(args.representatives)
    for name, winner in winners.items():
        source = winner if eukaryotic else args.all_bins / f"{name}.fa"
        shutil.copy2(source, destination / f"{name}.fa")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--domain", choices=("prokaryotic", "eukaryotic"), required=True)
    parser.add_argument("--qc-report", type=Path, required=True, help="CheckM2 or prepared EukCC TSV")
    parser.add_argument("--drep", type=Path, required=True, help="dRep work directory")
    prok = parser.add_argument_group("Required for prokaryotes")
    prok.add_argument("--all-bins", type=Path, help="Directory of candidate FASTAs")
    prok.add_argument("--completeness", type=float, help="Minimum completeness (percent)")
    prok.add_argument("--contamination", type=float, help="Maximum contamination (percent)")
    parser.add_argument("--final-report", type=Path, required=True, help="Output report (TSV)")
    parser.add_argument("--representatives", type=Path, required=True,
                        help="Output FASTA directory (existing contents will be deleted)")
    args = parser.parse_args()
    if args.domain == "prokaryotic":
        for key in ("all_bins", "completeness", "contamination"):
            if getattr(args, key) is None:
                parser.error(f"--{key.replace('_', '-')} is required for prokaryotes")
    finalize(args)


if __name__ == "__main__":
    main()
