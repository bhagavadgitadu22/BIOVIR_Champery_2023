from pathlib import Path
import csv
import shutil


def stem(value):
    return Path(str(value)).stem


drep_dir = Path(snakemake.input.drep)
cdb_file = drep_dir / "data_tables" / "Cdb.csv"
winners_dir = drep_dir / "dereplicated_genomes"
source_dir = Path(snakemake.input.all_bins)
representatives_dir = Path(snakemake.output.representatives)
hq_dir = Path(snakemake.output.hq)
representatives_dir.mkdir(parents=True, exist_ok=True)
hq_dir.mkdir(parents=True, exist_ok=True)

cluster_by_mag = {}
with cdb_file.open(newline="") as handle:
    reader = csv.DictReader(handle)
    if "genome" not in (reader.fieldnames or []):
        raise ValueError(f"No genome column in {cdb_file}")
    cluster_column = (
        "secondary_cluster"
        if "secondary_cluster" in reader.fieldnames
        else "primary_cluster"
    )
    for row in reader:
        cluster_by_mag[stem(row["genome"])] = row[cluster_column]

representatives = {
    path.stem
    for path in winners_dir.iterdir()
    if path.is_file() and path.suffix.lower() in {".fa", ".fna", ".fasta"}
}
if not representatives:
    raise ValueError(f"No dRep representatives found in {winners_dir}")

with Path(snakemake.input.report).open(newline="") as handle:
    reader = csv.DictReader(handle, delimiter="\t")
    rows = list(reader)
    input_columns = list(reader.fieldnames or [])

output_columns = input_columns + ["dRep_cluster", "Representation"]
representative_names = []
hq_names = []
with Path(snakemake.output.report).open("w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=output_columns, delimiter="\t")
    writer.writeheader()
    for row in rows:
        name = stem(row["Name"])
        if name not in cluster_by_mag:
            raise ValueError(f"MAG {name!r} is absent from dRep Cdb")
        is_representative = name in representatives
        row["dRep_cluster"] = cluster_by_mag[name]
        row["Representation"] = "Representative" if is_representative else "Cluster_member"
        writer.writerow(row)
        if not is_representative:
            continue
        source = source_dir / f"{name}.fa"
        if not source.is_file():
            raise FileNotFoundError(f"Representative FASTA not found: {source}")
        shutil.copy2(source, representatives_dir / source.name)
        representative_names.append(name)
        if row["Quality_level"] == "NC":
            shutil.copy2(source, hq_dir / source.name)
            hq_names.append(name)

with Path(snakemake.output.representative_names).open("w") as handle:
    handle.writelines(f"{name}\n" for name in representative_names)
with Path(snakemake.output.hq_names).open("w") as handle:
    handle.writelines(f"{name}\n" for name in hq_names)
