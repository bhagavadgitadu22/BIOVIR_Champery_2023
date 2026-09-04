from pathlib import Path
import csv
import shutil

report_file = Path(snakemake.input.report)
source_dir = Path(snakemake.input.bins)
output_dir = Path(snakemake.output.bins)
output_dir.mkdir(parents=True, exist_ok=True)

source_files = {
    path.stem: path
    for path in source_dir.iterdir()
    if path.is_file() and path.suffix.lower() in {".fa", ".fna", ".fasta"}
}

passing = set()
with report_file.open(newline="") as handle:
    for row in csv.DictReader(handle, delimiter="\t"):
        if row["pass.GUNC"].strip().lower() == "true":
            passing.add(Path(row["genome"]).stem)

missing = passing.difference(source_files)
if missing:
    raise FileNotFoundError(f"GUNC-passing FASTA files not found: {sorted(missing)}")

for name in sorted(passing):
    shutil.copy2(source_files[name], output_dir / source_files[name].name)
