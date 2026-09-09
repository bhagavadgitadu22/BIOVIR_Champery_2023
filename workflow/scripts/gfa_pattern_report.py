#!/usr/bin/env python3
"""Summarize assembly-graph context for viral cluster representatives."""

import argparse
import csv
import os
import tempfile
from collections import defaultdict, deque
from pathlib import Path


FASTA_SUFFIXES = {".fa", ".fna", ".fasta"}
RANKS = ("domain", "phylum", "class", "order", "family", "genus", "species")
OUTPUT_COLUMNS = (
    "sample", "virus_id", "parent_segment", "graph_segment_found",
    "viral_length_original_bp", "viral_length_corrected_bp",
    "component_id", "component_members_ge_1kb", "component_bp_ge_1kb",
    "viral_contigs_ge_1kb", "viral_bp_ge_1kb", "viral_bp_proportion",
    "mag_contigs_ge_1kb", "mag_bp_ge_1kb", "mag_bp_proportion",
    "unclassified_contigs_ge_1kb", "unclassified_bp_ge_1kb",
    "unclassified_bp_proportion", "viral_mag_overlap_contigs_ge_1kb",
    "mag_count", "drep_cluster_count", "dominant_mag", "dominant_mag_bp",
    "dominant_mag_bp_proportion", "dominant_mag_drep_cluster",
    "dominant_mag_representative", "dominant_mag_taxonomy",
    "left_neighbors_ge_1kb", "left_viral_neighbors_ge_1kb",
    "left_mag_neighbors_ge_1kb", "left_unclassified_neighbors_ge_1kb",
    "right_neighbors_ge_1kb", "right_viral_neighbors_ge_1kb",
    "right_mag_neighbors_ge_1kb", "right_unclassified_neighbors_ge_1kb",
    "left_right_same_mag", "deepest_shared_taxonomic_rank",
    "deepest_shared_taxon", "neighbor_taxonomy_ambiguous",
    "multi_mag_assignment_in_component",
)
LINK_COLUMNS = ("votu1_representative", "votu2_representative", "votu1", "votu2")


def fasta_ids(path):
    with open(path) as handle:
        for line in handle:
            if line.startswith(">"):
                identifier = line[1:].split()[0]
                if not identifier:
                    raise ValueError(f"Empty FASTA identifier in {path}")
                yield identifier


def segment_length(parts, path, line_number):
    sequence = parts[2]
    if sequence != "*":
        return len(sequence)
    for tag in parts[3:]:
        if tag.startswith("LN:i:"):
            return int(tag[5:])
    raise ValueError(f"Segment {parts[1]!r} has no sequence or LN tag in {path}:{line_number}")


def parse_gfa(path):
    lengths = {}
    links = []
    with open(path) as handle:
        for line_number, line in enumerate(handle, 1):
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if parts[0] == "S":
                if len(parts) < 3:
                    raise ValueError(f"Malformed S record in {path}:{line_number}")
                name = parts[1]
                length = segment_length(parts, path, line_number)
                if name in lengths and lengths[name] != length:
                    raise ValueError(f"Conflicting lengths for GFA segment {name!r}")
                lengths[name] = length
            elif parts[0] == "L":
                if len(parts) < 6 or parts[2] not in {"+", "-"} or parts[4] not in {"+", "-"}:
                    raise ValueError(f"Malformed L record in {path}:{line_number}")
                links.append((parts[1], parts[2], parts[3], parts[4]))
    if not lengths:
        raise ValueError(f"No segments found in GFA: {path}")
    adjacency = {name: set() for name in lengths}
    sides = {name: {"left": set(), "right": set()} for name in lengths}
    for source, source_orientation, target, target_orientation in links:
        if source not in lengths or target not in lengths:
            raise ValueError(f"GFA link refers to missing segment: {source!r} -> {target!r}")
        adjacency[source].add(target)
        adjacency[target].add(source)
        source_side = "right" if source_orientation == "+" else "left"
        target_side = "left" if target_orientation == "+" else "right"
        sides[source][source_side].add(target)
        sides[target][target_side].add(source)
    return lengths, adjacency, sides


def connected_components(adjacency):
    component_by_node = {}
    members = {}
    for seed in sorted(adjacency):
        if seed in component_by_node:
            continue
        queue = deque([seed])
        found = set()
        while queue:
            node = queue.popleft()
            if node in found:
                continue
            found.add(node)
            queue.extend(adjacency[node] - found)
        component_id = min(found)
        members[component_id] = found
        for node in found:
            component_by_node[node] = component_id
    return component_by_node, members


def raw_segment(identifier, sample):
    parent = identifier.split("|provirus", 1)[0]
    prefix = f"{sample}_"
    if not parent.startswith(prefix):
        return None
    return parent[len(prefix):]


def read_viruses(path, sample):
    all_nodes = set()
    representatives = []
    votus_by_node = defaultdict(list)
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"vOTU name", "Cluster representative", "Contig length (bp)", "Contig length post correction (bp)"}
        missing = required - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"Missing viral-statistics columns: {sorted(missing)}")
        for row in reader:
            virus_id = row["vOTU name"]
            node = raw_segment(virus_id, sample)
            if node is None:
                continue
            all_nodes.add(node)
            votus_by_node[node].append((virus_id, row["Cluster representative"]))
            if virus_id == row["Cluster representative"]:
                representatives.append((virus_id, node, row))
    for node in votus_by_node:
        votus_by_node[node].sort()
    return all_nodes, sorted(representatives), votus_by_node


def build_link_rows(adjacency, votus_by_node):
    """Return unique, canonically ordered vOTU pairs joined by direct GFA links."""
    rows = set()
    for first_node in sorted(adjacency):
        if first_node not in votus_by_node:
            continue
        for second_node in sorted(adjacency[first_node]):
            if second_node not in votus_by_node or second_node < first_node:
                continue
            for first_votu, first_representative in votus_by_node[first_node]:
                for second_votu, second_representative in votus_by_node[second_node]:
                    if first_votu == second_votu:
                        continue
                    first = (first_votu, first_representative)
                    second = (second_votu, second_representative)
                    if second[0] < first[0]:
                        first, second = second, first
                    rows.add((first[1], second[1], first[0], second[0]))
    return [dict(zip(LINK_COLUMNS, row)) for row in sorted(rows)]


def read_mag_statistics(path):
    result = {}
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"MAG name", "GTDB-Tk taxonomy", "dRep cluster", "Cluster representative"}
        missing = required - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"Missing MAG-statistics columns: {sorted(missing)}")
        for row in reader:
            name = row["MAG name"]
            if name in result:
                raise ValueError(f"Duplicate MAG statistics for {name}")
            result[name] = row
    return result


def read_mag_memberships(directory, sample, statistics):
    memberships = defaultdict(set)
    prefix = f"{sample}__"
    files = sorted(
        path for path in Path(directory).iterdir()
        if path.is_file() and path.suffix.lower() in FASTA_SUFFIXES and path.stem.startswith(prefix)
    )
    for path in files:
        mag = path.stem
        if mag not in statistics:
            raise ValueError(f"MAG {mag!r} is absent from MAG statistics")
        for identifier in fasta_ids(path):
            node = raw_segment(identifier, sample)
            if node is None:
                raise ValueError(f"Contig {identifier!r} in {mag} does not have sample prefix {sample!r}")
            memberships[node].add(mag)
    return memberships


def parse_taxonomy(text):
    values = []
    for rank, item in zip(RANKS, (text or "").split(";")):
        value = item.strip()
        if not value or value.lower() == "unclassified" or value.endswith("__"):
            break
        values.append((rank, value))
    return values


def deepest_shared_taxonomy(left_mags, right_mags, statistics):
    if not left_mags or not right_mags:
        return "NA", "NA"
    best = None
    for left in sorted(left_mags):
        left_tax = parse_taxonomy(statistics[left]["GTDB-Tk taxonomy"])
        for right in sorted(right_mags):
            right_tax = parse_taxonomy(statistics[right]["GTDB-Tk taxonomy"])
            shared = []
            for left_item, right_item in zip(left_tax, right_tax):
                if left_item != right_item:
                    break
                shared.append(left_item)
            if shared and (best is None or len(shared) > len(best)):
                best = shared
    return best[-1] if best else ("none", "none")


def proportion(numerator, denominator):
    return f"{numerator / denominator:.6f}" if denominator else "NA"


def neighbor_summary(nodes, viral_nodes, mag_memberships):
    viral = {node for node in nodes if node in viral_nodes}
    mag = {node for node in nodes if node in mag_memberships}
    unclassified = nodes - viral - mag
    mags = set().union(*(mag_memberships[node] for node in mag)) if mag else set()
    return len(nodes), len(viral), len(mag), len(unclassified), mags


def build_rows(sample, lengths, adjacency, sides, viral_nodes, representatives, mag_memberships, mag_statistics, min_length):
    component_by_node, components = connected_components(adjacency)
    rows = []
    for virus_id, node, viral_row in representatives:
        base = {
            "sample": sample,
            "virus_id": virus_id,
            "parent_segment": node,
            "graph_segment_found": str(node in lengths).lower(),
            "viral_length_original_bp": viral_row["Contig length (bp)"],
            "viral_length_corrected_bp": viral_row["Contig length post correction (bp)"],
        }
        if node not in lengths:
            rows.append({**{column: "NA" for column in OUTPUT_COLUMNS}, **base})
            continue
        component_id = component_by_node[node]
        eligible = {member for member in components[component_id] if lengths[member] >= min_length}
        total_bp = sum(lengths[member] for member in eligible)
        viral = eligible & viral_nodes
        mag = {member for member in eligible if member in mag_memberships}
        unclassified = eligible - viral - mag
        overlap = viral & mag
        mags = set().union(*(mag_memberships[member] for member in mag)) if mag else set()
        clusters = {mag_statistics[name]["dRep cluster"] for name in mags}
        mag_bp = defaultdict(int)
        for member in mag:
            for name in mag_memberships[member]:
                mag_bp[name] += lengths[member]
        dominant_mag = min(mag_bp, key=lambda name: (-mag_bp[name], name)) if mag_bp else None
        left_nodes = {n for n in sides[node]["left"] if lengths[n] >= min_length}
        right_nodes = {n for n in sides[node]["right"] if lengths[n] >= min_length}
        left = neighbor_summary(left_nodes, viral_nodes, mag_memberships)
        right = neighbor_summary(right_nodes, viral_nodes, mag_memberships)
        shared_rank, shared_taxon = deepest_shared_taxonomy(left[4], right[4], mag_statistics)
        same_mag = "NA" if not left[4] or not right[4] else str(bool(left[4] & right[4])).lower()
        dominant_stats = mag_statistics.get(dominant_mag, {})
        values = {
            **base,
            "component_id": component_id,
            "component_members_ge_1kb": len(eligible),
            "component_bp_ge_1kb": total_bp,
            "viral_contigs_ge_1kb": len(viral),
            "viral_bp_ge_1kb": sum(lengths[x] for x in viral),
            "viral_bp_proportion": proportion(sum(lengths[x] for x in viral), total_bp),
            "mag_contigs_ge_1kb": len(mag),
            "mag_bp_ge_1kb": sum(lengths[x] for x in mag),
            "mag_bp_proportion": proportion(sum(lengths[x] for x in mag), total_bp),
            "unclassified_contigs_ge_1kb": len(unclassified),
            "unclassified_bp_ge_1kb": sum(lengths[x] for x in unclassified),
            "unclassified_bp_proportion": proportion(sum(lengths[x] for x in unclassified), total_bp),
            "viral_mag_overlap_contigs_ge_1kb": len(overlap),
            "mag_count": len(mags),
            "drep_cluster_count": len(clusters),
            "dominant_mag": dominant_mag or "NA",
            "dominant_mag_bp": mag_bp.get(dominant_mag, 0),
            "dominant_mag_bp_proportion": proportion(mag_bp.get(dominant_mag, 0), total_bp),
            "dominant_mag_drep_cluster": dominant_stats.get("dRep cluster", "NA"),
            "dominant_mag_representative": dominant_stats.get("Cluster representative", "NA"),
            "dominant_mag_taxonomy": dominant_stats.get("GTDB-Tk taxonomy", "NA"),
            "left_neighbors_ge_1kb": left[0],
            "left_viral_neighbors_ge_1kb": left[1],
            "left_mag_neighbors_ge_1kb": left[2],
            "left_unclassified_neighbors_ge_1kb": left[3],
            "right_neighbors_ge_1kb": right[0],
            "right_viral_neighbors_ge_1kb": right[1],
            "right_mag_neighbors_ge_1kb": right[2],
            "right_unclassified_neighbors_ge_1kb": right[3],
            "left_right_same_mag": same_mag,
            "deepest_shared_taxonomic_rank": shared_rank,
            "deepest_shared_taxon": shared_taxon,
            "neighbor_taxonomy_ambiguous": str(len(left[4]) > 1 or len(right[4]) > 1).lower(),
            "multi_mag_assignment_in_component": str(any(len(mag_memberships[x]) > 1 for x in mag)).lower(),
        }
        rows.append(values)
    return rows


def write_rows(path, rows, columns=OUTPUT_COLUMNS):
    destination = Path(path)
    destination.parent.mkdir(parents=True, exist_ok=True)
    handle = tempfile.NamedTemporaryFile("w", newline="", delete=False, dir=destination.parent, prefix=f".{destination.name}.")
    try:
        with handle:
            writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        os.replace(handle.name, destination)
    except Exception:
        Path(handle.name).unlink(missing_ok=True)
        raise


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gfa", required=True)
    parser.add_argument("--viral-statistics", required=True)
    parser.add_argument("--mag-directory", required=True)
    parser.add_argument("--mag-statistics", required=True)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--min-length", type=int, default=1000)
    parser.add_argument("--output", required=True)
    parser.add_argument("--links-output", required=True)
    args = parser.parse_args(argv)
    if args.min_length < 1:
        raise ValueError("--min-length must be positive")
    lengths, adjacency, sides = parse_gfa(args.gfa)
    viral_nodes, representatives, votus_by_node = read_viruses(args.viral_statistics, args.sample)
    mag_statistics = read_mag_statistics(args.mag_statistics)
    mag_memberships = read_mag_memberships(args.mag_directory, args.sample, mag_statistics)
    rows = build_rows(
        args.sample, lengths, adjacency, sides, viral_nodes, representatives,
        mag_memberships, mag_statistics, args.min_length,
    )
    write_rows(args.output, rows)
    write_rows(args.links_output, build_link_rows(adjacency, votus_by_node), LINK_COLUMNS)


if __name__ == "__main__":
    main()
