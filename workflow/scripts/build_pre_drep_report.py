from pathlib import Path
import csv
import math


def key(value):
    return Path(value).stem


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


with Path(snakemake.input.checkm).open(newline="") as handle:
    checkm_rows = list(csv.DictReader(handle, delimiter="\t"))

gunc = {}
with Path(snakemake.input.gunc).open(newline="") as handle:
    for row in csv.DictReader(handle, delimiter="\t"):
        gunc[key(row["genome"])] = row["pass.GUNC"].strip().lower() == "true"

taxonomy = {}
for summary_name in (snakemake.input.bac, snakemake.input.arc):
    with Path(summary_name).open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            taxonomy[key(row["user_genome"])] = row["classification"]

minimum_completeness = float(snakemake.params.completeness)
maximum_contamination = float(snakemake.params.contamination)
source_dir = Path(snakemake.input.all_bins)
report_file = Path(snakemake.output.report)
report_file.parent.mkdir(parents=True, exist_ok=True)

columns = [
    "Name", "Completeness", "Contamination", "GUNC_pass", "Taxonomy",
    "Quality_level", "N50", "Intactness_score", "Pass_QC",
]
with report_file.open("w", newline="") as target:
    writer = csv.DictWriter(target, fieldnames=columns, delimiter="\t")
    writer.writeheader()
    for row in sorted(checkm_rows, key=lambda item: item["Name"]):
        name = key(row["Name"])
        completeness = float(row["Completeness"])
        contamination = float(row["Contamination"])
        passed_gunc = gunc.get(name, False)
        source = source_dir / f"{name}.fa"
        if not source.is_file():
            raise FileNotFoundError(f"MAG FASTA not found: {source}")
        n50 = fasta_n50(source)
        intactness = completeness - (5 * contamination) + (0.5 * math.log10(n50))
        if completeness >= 90 and contamination < 5 and passed_gunc:
            quality = "NC"
        elif completeness >= 50 and contamination < 10:
            quality = "MQ"
        else:
            quality = "LQ"
        passed_qc = (
            completeness >= minimum_completeness
            and contamination <= maximum_contamination
            and passed_gunc
        )
        writer.writerow({
            "Name": name,
            "Completeness": row["Completeness"],
            "Contamination": row["Contamination"],
            "GUNC_pass": str(passed_gunc),
            "Taxonomy": taxonomy.get(name, "Unclassified"),
            "Quality_level": quality,
            "N50": n50,
            "Intactness_score": f"{intactness:.6f}",
            "Pass_QC": str(passed_qc),
        })
