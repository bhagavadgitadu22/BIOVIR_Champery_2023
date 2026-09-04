from pathlib import Path
import csv


output_file = Path(snakemake.output.genome_info)
output_file.parent.mkdir(parents=True, exist_ok=True)
with Path(snakemake.input.report).open(newline="") as source, output_file.open(
    "w", newline=""
) as target:
    reader = csv.DictReader(source, delimiter="\t")
    writer = csv.writer(target)
    writer.writerow(["genome", "completeness", "contamination"])
    for row in reader:
        writer.writerow([
            f"{Path(row['Name']).stem}.fa",
            row["Completeness"],
            row["Contamination"],
        ])
