#!/usr/bin/env python3
"""Select virus-rich raw bins and concatenate each bin's contigs with N gaps."""

import argparse
import csv
import math
from pathlib import Path
import shutil
import subprocess
import sys
import re
from build_viral_statistics import keyed_table, clusters, value, deepmicroclass_tables, DMC_CLASSES, taxonomy_markers


REQUIRED = [
    "Assembly", "Source_binner", "Original_bin_ID", "Source_FASTA",
    "Contig_count", "Total_length", "Hard_fraction_EukaryoteVirus", "Hard_fraction_ProkaryoteVirus",
]
SELECTION_EXTRA = ["Name", "Hard_fraction_viral", "Selected", "Native_FASTA", "DeepMicroClass_viral_contig_count", "geNomad_viral_contig_count", "Both_viral_contig_count"]
INVENTORY_FIELDS = [
    "Name", "Merged_FASTA", "Native_length_bp", "Merged_length_bp", "Native_N_bases",
    "Inserted_N_bases", "Separator_length_bp", "Contig_N50_bp", "GC_fraction_ACGT",
]
LAYOUT_FIELDS = ["Name", "Contig_ID", "Contig_order", "Start_1based", "End_1based", "Length_bp", "Gap_after_bp"]


def read_table(path):
    with Path(path).open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return list(reader.fieldnames or []), list(reader)


def write_table(path, fields, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def read_fasta(path):
    records, pieces, name = [], [], None
    seen = set()
    with Path(path).open() as handle:
        for line in handle:
            if not line.strip():
                continue
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(pieces)))
                name = line[1:].split()[0]
                if name in seen:
                    raise ValueError(f"Duplicate contig {name!r} in {path}")
                seen.add(name)
                pieces = []
            elif name is None:
                raise ValueError(f"Sequence before FASTA header in {path}")
            else:
                pieces.append("".join(line.split()))
    if name is not None:
        records.append((name, "".join(pieces)))
    if not records or any(not sequence for _, sequence in records):
        raise ValueError(f"Empty FASTA or sequence in {path}")
    return records


def empty_output_directory(path):
    path = Path(path)
    if path.exists():
        shutil.rmtree(path)
    path.mkdir(parents=True)
    return path


def selected_rows(path):
    fields, rows = read_table(path)
    selected = [row for row in rows if row["Selected"] == "True"]
    names = [row["Name"] for row in selected]
    if len(set(names)) != len(names):
        raise ValueError("Duplicate selected viral-bin names")
    return fields, sorted(selected, key=lambda row: row["Name"])


def collect(args):
    if not 0 <= args.min_viral_fraction <= 1:
        raise ValueError("The viral-fraction threshold must be between zero and one")
    fields, rows, names = list(REQUIRED), [], set()
    if len(args.reports) != len(args.predictions) or len(args.reports) != len(args.genomad_reports):
        raise ValueError("Provide one DeepMicroClass and geNomad report per assembly report")
    evidence = {}
    for report, prediction, genomad in zip(args.reports, args.predictions, args.genomad_reports):
        scores = deepmicroclass_tables([prediction])
        viral = set()
        for name, row in scores.items():
            values = [float(row[c]) for c in DMC_CLASSES]
            maximum = max(values)
            if maximum > 0 and values.count(maximum) == 1 and DMC_CLASSES[values.index(maximum)] in ("EukaryoteVirus", "ProkaryoteVirus"):
                viral.add(name)
        _, calls = read_table(genomad)
        detected = {re.sub(r"\|provirus_\d+_\d+$", "", row["seq_name"]) for row in calls}
        evidence[report] = (viral, detected)
    for report in args.reports:
        columns, records = read_table(report)
        missing = set(REQUIRED) - set(columns)
        if missing:
            raise ValueError(f"Missing domain-report columns in {report}: {sorted(missing)}")
        fields.extend(column for column in columns if column not in fields)
        for row in records:
            name = f"{row['Assembly']}_{row['Source_binner']}_{row['Original_bin_ID']}"
            if name in names:
                raise ValueError(f"Duplicate viral-bin name: {name}")
            if any(c.isspace() for c in name) or "/" in name or "\\" in name:
                raise ValueError(f"Unsafe viral-bin name: {name}")
            names.add(name)
            fractions = [float(row[f"Hard_fraction_{domain}Virus"]) for domain in ("Eukaryote", "Prokaryote")]
            if any(not math.isfinite(x) or not 0 <= x <= 1 for x in fractions) or sum(fractions) > 1 + 1e-9:
                raise ValueError(f"Invalid viral fractions for {name}")
            viral_fraction = min(sum(fractions), 1.0)
            selected = viral_fraction > args.min_viral_fraction
            row.update(Name=name, Hard_fraction_viral=f"{viral_fraction:.12g}", Selected=str(selected),
                       Native_FASTA=str((Path(args.bins) / f"{name}.fa").resolve()) if selected else "")
            sequences = read_fasta(row["Source_FASTA"])
            contigs = {name for name, sequence in sequences}
            dmc, genomad = evidence[report]
            row.update(DeepMicroClass_viral_contig_count=len(contigs & dmc),
                       geNomad_viral_contig_count=len(contigs & genomad),
                       Both_viral_contig_count=len(contigs & dmc & genomad))
            if selected:
                if len(sequences) != int(row["Contig_count"]) or sum(len(s) for _, s in sequences) != int(row["Total_length"]):
                    raise ValueError(f"Domain-report count/length does not match FASTA for {name}")
            rows.append(row)
    destination = empty_output_directory(args.bins)
    for row in rows:
        if row["Selected"] == "True":
            shutil.copy2(row["Source_FASTA"], destination / f"{row['Name']}.fa")
    write_table(args.report, fields + SELECTION_EXTRA, sorted(rows, key=lambda row: row["Name"]))


def merge(args):
    if args.separator_length < 1:
        raise ValueError("The N separator must contain at least one base")
    _, rows = selected_rows(args.report)
    destination = empty_output_directory(args.bins)
    combined = Path(args.fasta)
    combined.parent.mkdir(parents=True, exist_ok=True)
    inventory, layout = [], []
    with combined.open("w") as all_fasta:
        for row in rows:
            records = read_fasta(row["Native_FASTA"])
            lengths = [len(sequence) for _, sequence in records]
            if len(records) != int(row["Contig_count"]) or sum(lengths) != int(row["Total_length"]):
                raise ValueError(f"Selected-bin count/length mismatch for {row['Name']}")
            name = row["Name"]
            sequence = ("N" * args.separator_length).join(sequence for _, sequence in records)
            text = f">{name}\n" + "".join(sequence[i:i + 80] + "\n" for i in range(0, len(sequence), 80))
            merged = destination / f"{name}.fa"
            merged.write_text(text)
            all_fasta.write(text)
            offset = 1
            for index, (contig, native_sequence) in enumerate(records):
                gap = args.separator_length if index < len(records) - 1 else 0
                layout.append(dict(zip(LAYOUT_FIELDS, [
                    name, contig, index + 1, offset, offset + len(native_sequence) - 1, len(native_sequence), gap,
                ])))
                offset += len(native_sequence) + gap
            cumulative, n50 = 0, 0
            for n50 in sorted(lengths, reverse=True):
                cumulative += n50
                if cumulative >= sum(lengths) / 2:
                    break
            native = "".join(s for _, s in records).upper()
            canonical = sum(native.count(base) for base in "ACGT")
            inventory.append(dict(zip(INVENTORY_FIELDS, [
                name, str(merged.resolve()), len(native), len(sequence), native.count("N"),
                args.separator_length * (len(records) - 1), args.separator_length, n50,
                f"{(native.count('G') + native.count('C')) / canonical:.12g}" if canonical else "NA",
            ])))
    write_table(args.inventory, INVENTORY_FIELDS, inventory)
    write_table(args.layout, LAYOUT_FIELDS, layout)


CHECKV_FIELDS = ["contig_id", "contig_length", "provirus", "proviral_length", "gene_count", "viral_genes", "host_genes", "checkv_quality", "miuvig_quality", "completeness", "completeness_method", "contamination", "kmer_freq", "warnings"]


def annotate(args):
    work = Path(args.work)
    work.mkdir(parents=True, exist_ok=True)
    if args.command == "checkv":
        if Path(args.fasta).stat().st_size:
            subprocess.run(["checkv", "end_to_end", "-t", str(args.threads), "-d", args.database, args.fasta, str(work)], check=True)
        else:
            write_table(work / "quality_summary.tsv", CHECKV_FIELDS, [])
    else:
        prefix = Path(args.fasta).stem
        if Path(args.fasta).stat().st_size:
            subprocess.run(["genomad", "end-to-end", "--disable-find-proviruses", "--threads", str(args.threads), args.fasta, str(work), args.database], check=True)
            for source, target in [(work / f"{prefix}_annotate/{prefix}_taxonomy.tsv", args.taxonomy),
                                   (work / f"{prefix}_summary/{prefix}_virus_summary.tsv", args.summary)]:
                Path(target).parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(source, target)
        else:
            write_table(args.taxonomy, ["seq_name", "n_genes_with_taxonomy", "lineage"], [])
            write_table(args.summary, ["seq_name", "virus_score", "taxonomy"], [])


def cluster(args):
    for path in (args.blast, args.ani, args.clusters, args.representatives, args.names):
        Path(path).parent.mkdir(parents=True, exist_ok=True)
    records = read_fasta(args.fasta) if Path(args.fasta).stat().st_size else []
    if len(records) > 1:
        subprocess.run(["blastn", "-num_threads", str(args.threads), "-query", args.fasta, "-subject", args.fasta,
                        "-outfmt", "6 std qlen slen", "-max_target_seqs", str(max(10000, len(records))), "-out", args.blast], check=True)
    else:
        Path(args.blast).write_text("")
    if Path(args.blast).stat().st_size:
        subprocess.run([sys.executable, str(Path(__file__).with_name("ani_calc.py")), "-i", args.blast, "-o", args.ani], check=True)
    else:
        Path(args.ani).write_text("qname\ttname\tnum_alns\tpid\tqcov\ttcov\n")
    if records:
        subprocess.run([sys.executable, str(Path(__file__).with_name("ani_clust.py")), "--fna", args.fasta,
                        "--ani", args.ani, "--checkv", args.checkv, "--out", args.clusters,
                        "--min_ani", str(args.min_ani), "--min_tcov", str(args.min_tcov), "--min_qcov", str(args.min_qcov)], check=True)
    else:
        Path(args.clusters).write_text("")
    membership = clusters(args.clusters)
    if set(membership) != {name for name, _ in records}:
        raise ValueError("Cluster membership differs from selected bins")
    representatives = {rep for rep, size in membership.values()}
    Path(args.names).write_text("".join(name + "\n" for name in sorted(representatives)))
    with open(args.representatives, "w") as handle:
        for name, sequence in records:
            if name in representatives:
                handle.write(f">{name}\n{sequence}\n")


def statistics(args):
    fields, rows = selected_rows(args.report)
    inventory_fields, entries = read_table(args.inventory)
    inventory = {row["Name"]: row for row in entries}
    names = {row["Name"] for row in rows}
    if len(inventory) != len(entries) or inventory.keys() != names:
        raise ValueError("Selected bins and joined-bin inventory differ")
    cv = keyed_table(args.checkv, "contig_id")
    taxonomy = keyed_table(args.taxonomy, "seq_name")
    summary = keyed_table(args.summary, "seq_name")
    membership = clusters(args.clusters)
    if set(cv) != names or set(membership) != names:
        raise ValueError("CheckV/cluster membership differs from selected bins")
    cv_fields, _ = read_table(args.checkv)
    gs_fields, _ = read_table(args.summary)
    extra = ["CheckV_" + c for c in cv_fields if c != "contig_id"] + ["geNomad_" + c for c in gs_fields if c not in ("seq_name", "taxonomy")]
    extra += ["geNomad_taxonomic_markers", "geNomad_provirus", "geNomad_taxonomy", "geNomad_detected", "Cluster_representative", "Cluster_size", "Selected_representative"]
    fields += [field for field in inventory_fields if field not in fields] + extra
    output = []
    for row in rows:
        name = row["Name"]
        row.update(inventory[name])
        row.update({"CheckV_" + c: value(cv[name], c) for c in cv_fields if c != "contig_id"})
        row.update({"geNomad_" + c: value(summary.get(name, {}), c) for c in gs_fields if c not in ("seq_name", "taxonomy")})
        rep, size = membership[name]
        row.update(geNomad_taxonomy=value(taxonomy.get(name, {}), "lineage", "taxonomy", default=value(summary.get(name, {}), "taxonomy")),
                   geNomad_taxonomic_markers=taxonomy_markers(taxonomy.get(name, {})),
                   geNomad_provirus="Not assessed", geNomad_detected=name in summary, Cluster_representative=rep, Cluster_size=size, Selected_representative=name == rep)
        output.append(row)
    write_table(args.output, fields, output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    p = commands.add_parser("collect")
    p.add_argument("--reports", nargs="*", default=[])
    p.add_argument("--predictions", nargs="*", default=[])
    p.add_argument("--genomad-reports", nargs="*", default=[])
    p.add_argument("--min-viral-fraction", type=float, required=True)
    for key in ("bins", "report"):
        p.add_argument("--" + key, required=True)
    p.set_defaults(func=collect)
    p = commands.add_parser("merge")
    for key in ("report", "bins", "fasta", "inventory", "layout"):
        p.add_argument("--" + key, required=True)
    p.add_argument("--separator-length", type=int, required=True)
    p.set_defaults(func=merge)
    p = commands.add_parser("statistics")
    for key in ("report", "inventory", "output", "checkv", "taxonomy", "summary", "clusters"):
        p.add_argument("--" + key, required=True)
    p.set_defaults(func=statistics)
    for command in ("checkv", "genomad"):
        p = commands.add_parser(command)
        for key in ("fasta", "database", "work"):
            p.add_argument("--" + key, required=True)
        p.add_argument("--threads", type=int, default=1)
        if command == "genomad":
            for key in ("taxonomy", "summary"):
                p.add_argument("--" + key, required=True)
        p.set_defaults(func=annotate)
    p = commands.add_parser("cluster")
    for key in ("fasta", "checkv", "blast", "ani", "clusters", "representatives", "names"):
        p.add_argument("--" + key, required=True)
    p.add_argument("--threads", type=int, default=1)
    for key, default in (("min-ani", 95), ("min-tcov", 85), ("min-qcov", 0)):
        p.add_argument("--" + key, type=float, default=default)
    p.set_defaults(func=cluster)
    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
