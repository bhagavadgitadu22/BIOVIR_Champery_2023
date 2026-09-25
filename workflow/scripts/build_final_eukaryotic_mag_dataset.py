#!/usr/bin/env python3
"""Join EukCC quality and dRep membership; collect representative FASTAs."""
import argparse
from pathlib import Path
import shutil
from extract_eukaryotic_candidates import read_table, write_table, unique_rows, fastas, empty_output_directory
from prepare_eukaryotic_drep import QC_FIELDS

FINAL_FIELDS = QC_FIELDS + ["dRep_cluster", "Cluster_representative", "Cluster_size", "Representation"]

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
    all_rows = []
    destination = empty_output_directory(args.bins)
    for name in sorted(qc):
        cluster = clusters.get(name, "")
        row = dict(qc[name], dRep_cluster=cluster,
                   Cluster_representative=representative_by_cluster.get(cluster, ""),
                   Cluster_size=sizes[cluster] if cluster else "",
                   Representation="Representative" if name in winners else
                   "Cluster_member" if cluster else "Filtered_by_EukCC")
        all_rows.append(row)
        if name in winners:
            shutil.copy2(winners[name], destination / f"{name}.fa")
    write_table(args.final_report, FINAL_FIELDS, all_rows)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("report", "drep", "bins", "final-report"):
        parser.add_argument("--" + key, required=True)
    finalize(parser.parse_args())


if __name__ == "__main__":
    main()
