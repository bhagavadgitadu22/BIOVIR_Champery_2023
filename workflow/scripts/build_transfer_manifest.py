"""Build a checked, RESULTS_DIR-relative cross-cluster transfer manifest."""

import hashlib
from pathlib import Path


results_dir = Path(snakemake.params.results_dir).resolve()
scan_results_dir = getattr(snakemake.params, "scan_results_dir", False)
allow_empty = getattr(snakemake.params, "allow_empty", False)


def relative_to_results(path):
    # Full backups must preserve paths of symlinks inside RESULTS_DIR. Explicit
    # cross-cluster manifests retain their original stricter resolved-path check.
    resolved = path.absolute() if scan_results_dir else path.resolve()
    try:
        return resolved.relative_to(results_dir)
    except ValueError as error:
        raise ValueError(f"Transfer input is outside RESULTS_DIR: {resolved}") from error


output_paths = {Path(path).resolve() for path in snakemake.output}
output_directories = {path.parent for path in output_paths}


def eligible(path):
    resolved = path.resolve()
    return (
        path.is_file()
        and (scan_results_dir or path.name != ".snakemake_timestamp")
        and resolved not in output_paths
        and not any(directory == resolved or directory in resolved.parents for directory in output_directories)
    )


files = []
if scan_results_dir:
    if not results_dir.is_dir():
        raise FileNotFoundError(f"Missing results directory: {results_dir}")
    files.extend(path for path in sorted(results_dir.rglob("*")) if eligible(path))
else:
    for input_name in map(Path, snakemake.input):
        if not input_name.exists():
            raise FileNotFoundError(f"Missing transfer input: {input_name}")
        if input_name.is_dir():
            files.extend(path for path in sorted(input_name.rglob("*")) if eligible(path))
        elif eligible(input_name):
            files.append(input_name)

normalise_path = Path.absolute if scan_results_dir else Path.resolve
files = sorted({normalise_path(path) for path in files}, key=relative_to_results)
if not files:
    raise ValueError("The transfer manifest would be empty")

records = []
for path in files:
    size = path.stat().st_size
    if size == 0 and not allow_empty:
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
    # Include the transfer controls themselves so rsync creates their parents
    # in the same copy. They cannot checksum themselves recursively.
    handle.writelines(
        f"{relative_to_results(path).as_posix()}\n"
        for path in (manifest, file_list, checksums, ready)
    )

with checksums.open("w", newline="\n") as handle:
    handle.writelines(
        f"{checksum}  {relative_path}\n"
        for relative_path, _, checksum in records
    )

ready.write_text(f"{len(records)} files verified\n", newline="\n")
