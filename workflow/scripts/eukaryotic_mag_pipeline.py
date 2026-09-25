#!/usr/bin/env python3
"""Recover MetaWRAP-rejected raw bins, assess with EukCC, and dereplicate."""

import argparse
import csv
import math
from pathlib import Path
import shutil
import subprocess


FASTA_SUFFIXES = {".fa", ".fna", ".fasta"}
SELECTION_FIELDS = [
    "Name", "Assembly", "Source_binner", "Original_bin_ID", "Source_FASTA",
    "Contig_count", "Total_length", "MetaWRAP_retained_bases",
    "MetaWRAP_retained_fraction", "Hard_fraction_Eukaryote", "Candidate", "FASTA",
]
QUALITY_FIELDS = ["Name", "Completeness", "Contamination", "EukCC_lineage", "EukCC_status"]
QC_FIELDS = SELECTION_FIELDS + QUALITY_FIELDS[1:] + ["N50", "Intactness_score", "Pass_QC"]
FINAL_FIELDS = QC_FIELDS + ["dRep_cluster", "Cluster_representative", "Cluster_size", "Representation"]


def read_table(path, delimiter="\t"):
    with Path(path).open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter=delimiter))


def write_table(path, fields, rows, delimiter="\t"):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter=delimiter, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def unique_rows(rows):
    result = {}
    for row in rows:
        name = row["Name"]
        if name in result:
            raise ValueError(f"Duplicate MAG name: {name}")
        result[name] = row
    return result


def fastas(directory):
    directory = Path(directory)
    if not directory.is_dir():
        raise FileNotFoundError(directory)
    return sorted(p for p in directory.iterdir() if p.is_file() and p.suffix.lower() in FASTA_SUFFIXES)


def fasta_lengths(path):
    lengths = {}
    name = None
    with Path(path).open() as handle:
        for line in handle:
            if not line.strip():
                continue
            if line.startswith(">"):
                name = line[1:].split()[0]
                if name in lengths:
                    raise ValueError(f"Duplicate contig {name!r} in {path}")
                lengths[name] = 0
            elif name is None:
                raise ValueError(f"Sequence before FASTA header in {path}")
            else:
                lengths[name] += len("".join(line.split()))
    if not lengths or any(length == 0 for length in lengths.values()):
        raise ValueError(f"Empty FASTA or sequence in {path}")
    return lengths


def empty_output_directory(path):
    """Clear a dedicated generated output directory, never an input directory."""
    path = Path(path)
    if path.exists():
        shutil.rmtree(path)
    path.mkdir(parents=True)
    return path


def extract(args):
    domains = {}
    for row in read_table(args.domain_report):
        key = (row["Assembly"], row["Source_binner"], row["Original_bin_ID"])
        if key in domains:
            raise ValueError(f"Duplicate bin in domain report: {key}")
        fraction = float(row["Hard_fraction_Eukaryote"])
        if not math.isfinite(fraction) or not 0 <= fraction <= 1:
            raise ValueError(f"Invalid Eukaryote fraction for {key}")
        domains[key] = fraction
    retained = {}
    for path in fastas(args.refined):
        for contig, length in fasta_lengths(path).items():
            if contig in retained and retained[contig] != length:
                raise ValueError(f"Inconsistent refined contig length: {contig}")
            retained[contig] = length
    rows = []
    names = set()
    for binner in ("metabat2", "comebin", "metacat"):
        for path in fastas(getattr(args, binner)):
            name = f"{args.assembly}_{binner}_{path.stem}"
            if name in names:
                raise ValueError(f"Duplicate MAG name across raw bins: {name}")
            if any(c.isspace() for c in name) or "/" in name or "\\" in name:
                raise ValueError(f"Unsafe MAG name: {name}")
            names.add(name)
            lengths = fasta_lengths(path)
            for contig in lengths.keys() & retained.keys():
                if lengths[contig] != retained[contig]:
                    raise ValueError(f"Raw/refined length mismatch for {contig}")
            total = sum(lengths.values())
            overlap = sum(length for contig, length in lengths.items() if contig in retained)
            key = (args.assembly, binner, path.stem)
            if key not in domains:
                raise ValueError(f"Raw bin is missing from domain report: {key}")
            fraction = domains[key]
            rejected = overlap < total if args.policy == "any_unrepresented" else overlap == 0
            candidate = rejected and fraction > args.min_eukaryote_fraction
            rows.append(dict(zip(SELECTION_FIELDS, [
                name, args.assembly, binner, path.stem, str(path.resolve()),
                len(lengths), total, overlap, f"{overlap / total:.12g}",
                fraction, str(candidate), str((Path(args.bins) / f"{name}.fa").resolve()) if candidate else "",
            ])))
    destination = empty_output_directory(args.bins)
    for row in rows:
        if row["Candidate"] == "True":
            shutil.copy2(row["Source_FASTA"], destination / f"{row['Name']}.fa")
    write_table(args.report, SELECTION_FIELDS, sorted(rows, key=lambda r: r["Name"]))


def inventory(args):
    all_rows = unique_rows(row for path in args.reports for row in read_table(path))
    ordered = [all_rows[name] for name in sorted(all_rows)]
    candidates = [row for row in ordered if row["Candidate"] == "True"]
    for row in candidates:
        if not Path(row["FASTA"]).is_file():
            raise FileNotFoundError(row["FASTA"])
    write_table(args.inventory, SELECTION_FIELDS, candidates)
    write_table(args.report, SELECTION_FIELDS, ordered)


def assess(args):
    work = empty_output_directory(args.work)
    command = ["eukcc", "single", "--DNA", "--db", args.database, "--threads", str(args.threads),
               "--out", str(work), args.fasta]
    result = subprocess.run(command, check=False)
    status = {201: "No_marker_set", 204: "No_proteins"}.get(result.returncode)
    if result.returncode and status is None:
        raise subprocess.CalledProcessError(result.returncode, command)
    quality = dict.fromkeys(QUALITY_FIELDS, "")
    quality.update(Name=Path(args.fasta).stem, EukCC_status=status or "Assessed")
    if result.returncode == 0:
        # EukCC releases have used both names; older .csv files can be tab-separated.
        result_files = [p for p in (work / "eukcc.tsv", work / "eukcc.csv") if p.is_file()]
        if len(result_files) != 1:
            raise ValueError(f"Expected one EukCC result table in {work}")
        with result_files[0].open() as handle:
            delimiter = "\t" if "\t" in handle.readline() else ","
        estimates = read_table(result_files[0], delimiter)
        if len(estimates) != 1:
            raise ValueError(f"Expected one EukCC result for {args.fasta}")
        row = estimates[0]
        if Path(row["fasta"]).name != Path(args.fasta).name:
            raise ValueError(f"EukCC reported a different FASTA: {row['fasta']}")
        comp, cont = float(row["completeness"]), float(row["contamination"])
        if not all(math.isfinite(x) and x >= 0 for x in (comp, cont)) or comp > 100:
            raise ValueError(f"Invalid EukCC quality values for {args.fasta}")
        quality.update(Completeness=comp, Contamination=cont, EukCC_lineage=row.get("ncbi_lng", ""))
    write_table(args.output, QUALITY_FIELDS, [quality])


def prepare(args):
    candidates = unique_rows(read_table(args.inventory))
    estimates = unique_rows(row for path in args.quality for row in read_table(path))
    if candidates.keys() != estimates.keys():
        raise ValueError("Candidate inventory and EukCC result names differ")
    rows, genome_info = [], []
    destination = empty_output_directory(args.bins)
    for name in sorted(candidates):
        row = dict(candidates[name], **{k: v for k, v in estimates[name].items() if k != "Name"})
        lengths = sorted(fasta_lengths(row["FASTA"]).values(), reverse=True)
        total = sum(lengths)
        cumulative = 0
        for n50 in lengths:
            cumulative += n50
            if cumulative >= total / 2:
                break
        passed, score = False, ""
        if row["EukCC_status"] == "Assessed":
            comp, cont = float(row["Completeness"]), float(row["Contamination"])
            if not all(math.isfinite(x) and x >= 0 for x in (comp, cont)) or comp > 100:
                raise ValueError(f"Invalid quality values for {name}")
            passed = comp >= args.completeness and cont < args.contamination
            score = f"{comp - 5 * cont + 0.5 * math.log10(n50):.6f}"
            if passed:
                shutil.copy2(row["FASTA"], destination / f"{name}.fa")
                genome_info.append({"genome": f"{name}.fa", "completeness": comp, "contamination": cont})
        row.update(N50=n50, Intactness_score=score, Pass_QC=str(passed))
        rows.append(row)
    write_table(args.report, QC_FIELDS, rows)
    write_table(args.genome_info, ["genome", "completeness", "contamination"], genome_info, ",")


def dereplicate(args):
    genomes = fastas(args.bins)
    info = read_table(args.genome_info, ",")
    if len(info) != len(genomes) or {r["genome"] for r in info} != {p.name for p in genomes}:
        raise ValueError("Passing FASTAs and dRep genomeInfo differ")
    work = empty_output_directory(args.work)
    if len(genomes) <= 1:
        # dRep's pairwise clustering requires multiple genomes. Empty and singleton
        # datasets have an unambiguous result and need no external tool invocation.
        winners = work / "dereplicated_genomes"
        winners.mkdir()
        clusters = []
        if genomes:
            shutil.copy2(genomes[0], winners / genomes[0].name)
            clusters.append({"genome": genomes[0].name, "secondary_cluster": "1_1"})
        write_table(work / "data_tables/Cdb.csv", ["genome", "secondary_cluster"], clusters, ",")
    else:
        subprocess.run([
            "dRep", "dereplicate", str(work), "-p", str(args.threads),
            "-comp", str(args.completeness), "-con", str(args.contamination),
            "-l", "0", "-sa", str(args.ani), "-nc", str(args.coverage),
            "-comW", "1", "-conW", "5", "-strW", "0", "-N50W", "0.5", "-sizeW", "0", "-centW", "0",
            "--genomeInfo", args.genome_info, "-g", *map(str, genomes),
        ], check=True)
    write_table(work / "run_status.tsv", ["Input_count", "Mode"], [{
        "Input_count": len(genomes), "Mode": "dRep" if len(genomes) > 1 else "singleton" if genomes else "empty",
    }])


def finalize(args):
    qc = unique_rows(read_table(args.report))
    clusters = {}
    for row in read_table(Path(args.drep) / "data_tables/Cdb.csv", ","):
        name = Path(row["genome"]).stem
        if name in clusters:
            raise ValueError(f"Duplicate clustered MAG: {name}")
        if name not in qc or qc[name]["Pass_QC"] != "True":
            raise ValueError(f"Clustered MAG did not pass EukCC QC: {name}")
        clusters[name] = row["secondary_cluster"]
    passing = {name for name, row in qc.items() if row["Pass_QC"] == "True"}
    if passing != clusters.keys():
        raise ValueError("Not all EukCC-passing MAGs appear in dRep clusters")
    winners = {p.stem: p for p in fastas(Path(args.drep) / "dereplicated_genomes")}
    representative_by_cluster = {}
    for name in winners:
        if name not in clusters or clusters[name] in representative_by_cluster:
            raise ValueError(f"Invalid or duplicate cluster representative: {name}")
        representative_by_cluster[clusters[name]] = name
    if set(clusters.values()) != representative_by_cluster.keys():
        raise ValueError("Some dRep clusters lack a representative")
    from collections import Counter
    sizes = Counter(clusters.values())
    all_rows, clustered_rows = [], []
    destination = empty_output_directory(args.bins)
    for name in sorted(qc):
        cluster = clusters.get(name, "")
        row = dict(qc[name], dRep_cluster=cluster,
                   Cluster_representative=representative_by_cluster.get(cluster, ""),
                   Cluster_size=sizes[cluster] if cluster else "",
                   Representation="Representative" if name in winners else
                   "Cluster_member" if cluster else "Filtered_by_EukCC")
        all_rows.append(row)
        if cluster:
            clustered_rows.append(row)
        if name in winners:
            shutil.copy2(winners[name], destination / f"{name}.fa")
    write_table(args.final_report, FINAL_FIELDS, all_rows)
    write_table(args.statistics, FINAL_FIELDS, clustered_rows)
    write_table(args.inventory, ["MAG", "FASTA"], [
        {"MAG": name, "FASTA": str((destination / f"{name}.fa").resolve())} for name in sorted(winners)
    ])
    Path(args.names).write_text("".join(f"{name}\n" for name in sorted(winners)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    p = commands.add_parser("extract")
    for key in ("assembly", "refined", "metabat2", "comebin", "metacat", "domain-report", "bins", "report"):
        p.add_argument("--" + key, required=True)
    p.add_argument("--policy", choices=["any_unrepresented", "zero_overlap"], required=True)
    p.add_argument("--min-eukaryote-fraction", type=float, required=True)
    p.set_defaults(func=extract)
    p = commands.add_parser("inventory")
    p.add_argument("--reports", nargs="*", default=[])
    for key in ("inventory", "report"):
        p.add_argument("--" + key, required=True)
    p.set_defaults(func=inventory)
    p = commands.add_parser("assess")
    for key in ("fasta", "database", "work", "output"):
        p.add_argument("--" + key, required=True)
    p.add_argument("--threads", type=int, required=True)
    p.set_defaults(func=assess)
    p = commands.add_parser("prepare")
    for key in ("inventory", "bins", "report", "genome-info"):
        p.add_argument("--" + key, required=True)
    p.add_argument("--quality", nargs="*", default=[])
    for key in ("completeness", "contamination"):
        p.add_argument("--" + key, type=float, required=True)
    p.set_defaults(func=prepare)
    p = commands.add_parser("dereplicate")
    for key in ("bins", "genome-info", "work"):
        p.add_argument("--" + key, required=True)
    for key in ("completeness", "contamination", "ani", "coverage"):
        p.add_argument("--" + key, type=float, required=True)
    p.add_argument("--threads", type=int, required=True)
    p.set_defaults(func=dereplicate)
    p = commands.add_parser("finalize")
    for key in ("report", "drep", "bins", "final-report", "statistics", "names", "inventory"):
        p.add_argument("--" + key, required=True)
    p.set_defaults(func=finalize)
    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
