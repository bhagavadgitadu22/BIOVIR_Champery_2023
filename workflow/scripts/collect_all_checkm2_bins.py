from pathlib import Path
import csv
import shutil

output_dir = Path(snakemake.output.bins)
output_dir.mkdir(parents=True, exist_ok=True)
output_report = Path(snakemake.output.quality)
output_report.parent.mkdir(parents=True, exist_ok=True)

fieldnames = None
combined_rows = []
seen_names = set()
for assembly, report_name, bin_dir_name in zip(snakemake.params.assemblies, snakemake.input.reports, snakemake.input.bins):
    bin_dir = Path(bin_dir_name)
    source_files = {}
    for path in sorted(bin_dir.iterdir()):
        if path.is_file() and path.suffix.lower() in {".fa", ".fna", ".fasta"}:
            if path.stem in source_files:
                raise ValueError(f"Duplicate MAG name {path.stem!r} in {bin_dir}")
            source_files[path.stem] = path
    with Path(report_name).open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if fieldnames is None:
            fieldnames = list(reader.fieldnames or [])
        for row in reader:
            path = Path(row["Name"])
            original_name = path.stem if path.suffix.lower() in {".fa", ".fna", ".fasta"} else path.name
            source = source_files.get(original_name)
            if source is None:
                raise FileNotFoundError(
                    f"No FASTA found for CheckM2 MAG {row['Name']!r} in {bin_dir}"
                )
            unique_name = f"{assembly}_{original_name}"
            if unique_name in seen_names:
                raise ValueError(f"Duplicate pooled MAG name: {unique_name}")
            seen_names.add(unique_name)
            row["Name"] = unique_name
            combined_rows.append(row)
            shutil.copy2(source, output_dir / f"{unique_name}.fa")

if not fieldnames:
    raise ValueError("No CheckM2 columns were found")

with output_report.open("w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
    writer.writeheader()
    writer.writerows(combined_rows)
