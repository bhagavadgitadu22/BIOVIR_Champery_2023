from pathlib import Path
import csv

input_file = Path(snakemake.input.checkm)
output_file = Path(snakemake.output.genome_info)
output_file.parent.mkdir(parents=True, exist_ok=True)

with input_file.open(newline="") as source, output_file.open("w", newline="") as target:
    reader = csv.DictReader(source, delimiter="\t")
    writer = csv.writer(target)
    writer.writerow(["genome", "completeness", "contamination"])
    for row in reader:
        name = Path(row["Name"]).stem + ".fa"
        writer.writerow([name, row["Completeness"], row["Contamination"]])
