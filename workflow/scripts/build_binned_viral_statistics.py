#!/usr/bin/env python3
"""Combine selected-bin provenance, CheckV, geNomad, and clustering results."""
import argparse
from collect_viral_bins import selected_rows, read_table, write_table
from build_viral_statistics import keyed_table, clusters, value, taxonomy_markers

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
    for key in ("report", "inventory", "output", "checkv", "taxonomy", "summary", "clusters"):
        parser.add_argument("--" + key, required=True)
    statistics(parser.parse_args())


if __name__ == "__main__":
    main()
