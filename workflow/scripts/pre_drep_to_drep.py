from pathlib import Path
import csv

output_file = Path(snakemake.output.genome_info)
output_file.parent.mkdir(parents=True, exist_ok=True)
with Path(snakemake.input.checkm).open(newline="") as source, output_file.open(
    "w", newline=""
) as target:
    reader = csv.DictReader(source, delimiter="\t")
    writer = csv.writer(target)
    writer.writerow(["genome", "completeness", "contamination"])
    for row in reader:
        path = Path(row["Name"])
        name = path.stem if path.suffix.lower() in {".fa", ".fna", ".fasta"} else path.name
        writer.writerow([
            f"{name}.fa",
            row["Completeness"],
            row["Contamination"],
        ])
