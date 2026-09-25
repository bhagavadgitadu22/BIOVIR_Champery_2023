"""Build the single all-candidate MAG report and representative FASTA dataset."""
from pathlib import Path
from collections import Counter
import csv
import math
import shutil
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


checkm, checkm_fields = read_checkm(snakemake.input.checkm)
taxonomy = read_taxonomy([snakemake.input.bac, snakemake.input.arc])
drep = Path(snakemake.input.drep)
clusters = read_clusters(drep / "data_tables/Cdb.csv")
representatives = {p.stem for p in (drep / "dereplicated_genomes").iterdir()
                   if p.is_file() and p.suffix.lower() in FASTA_SUFFIXES}
if not representatives:
    raise ValueError("No dRep representatives found")
if set(clusters) - set(checkm):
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
sizes = Counter(clusters.values())
source_dir = Path(snakemake.input.all_bins)
minimum_completeness = float(snakemake.params.completeness)
maximum_contamination = float(snakemake.params.contamination)
rows = []
for name, checkm_row in sorted(checkm.items()):
    source = source_dir / f"{name}.fa"
    if not source.is_file():
        raise FileNotFoundError(f"MAG FASTA not found: {source}")
    completeness = float(checkm_row["Completeness"])
    contamination = float(checkm_row["Contamination"])
    n50 = fasta_n50(source)
    quality = "NC" if completeness >= 90 and contamination < 5 else "MQ" if completeness >= 50 and contamination < 10 else "LQ"
    cluster = clusters.get(name, "")
    rows.append({**checkm_row, "Name": name, "Taxonomy": taxonomy.get(name, "Unclassified"),
                 "Quality_level": quality, "N50": n50,
                 "Intactness_score": f"{completeness - 5 * contamination + .5 * math.log10(n50):.6f}",
                 "Pass_QC": str(completeness >= minimum_completeness and contamination <= maximum_contamination),
                 "dRep_cluster": cluster,
                 "Representation": "Representative" if name in representatives else "Cluster_member" if name in clusters else "Filtered_by_dRep",
                 "Cluster_representative": representative_by_cluster.get(cluster, ""),
                 "Cluster_size": sizes.get(cluster, "")})
columns = list(dict.fromkeys(["Name", *checkm_fields, "Taxonomy", "Quality_level", "N50", "Intactness_score", "Pass_QC",
                            "dRep_cluster", "Representation", "Cluster_representative", "Cluster_size"]))
report = Path(snakemake.output.report)
report.parent.mkdir(parents=True, exist_ok=True)
with report.open("w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
destination = Path(snakemake.output.representatives)
if destination.exists():
    shutil.rmtree(destination)
destination.mkdir(parents=True)
for name in sorted(representatives):
    shutil.copy2(source_dir / f"{name}.fa", destination / f"{name}.fa")
