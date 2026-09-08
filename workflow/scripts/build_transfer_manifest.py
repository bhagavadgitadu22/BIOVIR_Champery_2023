"""Build a checked, RESULTS_DIR-relative cross-cluster transfer manifest."""

import hashlib
from pathlib import Path


results_dir = Path(snakemake.params.results_dir).resolve()


def relative_to_results(path):
    resolved = path.resolve()
    try:
        return resolved.relative_to(results_dir)
    except ValueError as error:
        raise ValueError(f"Transfer input is outside RESULTS_DIR: {resolved}") from error


files = []
for input_name in map(Path, snakemake.input):
    if not input_name.exists():
        raise FileNotFoundError(f"Missing transfer input: {input_name}")
    if input_name.is_dir():
        files.extend(
            path
            for path in sorted(input_name.rglob("*"))
            if path.is_file() and path.name != ".snakemake_timestamp"
        )
    else:
        files.append(input_name)

files = sorted(set(map(Path.resolve, files)), key=relative_to_results)
if not files:
    raise ValueError("The transfer manifest would be empty")

records = []
for path in files:
    size = path.stat().st_size
    if size == 0:
        raise ValueError(f"Refusing to transfer empty file: {path}")
    checksum = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            checksum.update(chunk)
    records.append((relative_to_results(path).as_posix(), size, checksum.hexdigest()))

manifest = Path(snakemake.output.manifest)
file_list = Path(snakemake.output.files)
checksums = Path(snakemake.output.checksums)
ready = Path(snakemake.output.ready)
manifest.parent.mkdir(parents=True, exist_ok=True)

with manifest.open("w", newline="\n") as handle:
    handle.write("relative_path\tsize_bytes\tsha256\n")
    for relative_path, size, checksum in records:
        handle.write(f"{relative_path}\t{size}\t{checksum}\n")

with file_list.open("w", newline="\n") as handle:
    handle.writelines(f"{relative_path}\n" for relative_path, _, _ in records)

with checksums.open("w", newline="\n") as handle:
    handle.writelines(
        f"{checksum}  {relative_path}\n"
        for relative_path, _, checksum in records
    )

ready.write_text(f"{len(records)} files verified\n", newline="\n")
