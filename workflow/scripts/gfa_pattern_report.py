#!/usr/bin/env python3
"""Build normalized component, per-vOTU, and vOTU-pair GFA reports."""

import argparse
import csv
import os
import tempfile
from collections import defaultdict, deque
from itertools import combinations
from pathlib import Path

FASTA_SUFFIXES = {".fa", ".fna", ".fasta"}
RANKS = ("domain", "phylum", "class", "order", "family", "genus", "species")

COMPONENT_COLUMNS = (
    "sample", "component_id", "graph_segment_count", "graph_bp", "graph_link_count",
    "segments_ge_1kb", "bp_ge_1kb", "viral_segments_ge_1kb", "viral_bp_ge_1kb",
    "viral_bp_proportion_ge_1kb", "mag_segments_ge_1kb", "mag_bp_ge_1kb",
    "mag_bp_proportion_ge_1kb", "unclassified_segments_ge_1kb",
    "unclassified_bp_ge_1kb", "unclassified_bp_proportion_ge_1kb",
    "viral_mag_overlap_segments_ge_1kb", "viral_mag_overlap_bp_ge_1kb",
    "viral_viral_link_count", "viral_mag_link_count", "mag_count", "drep_cluster_count",
    "multi_mag_ambiguity", "dominant_mag", "dominant_mag_segments_ge_1kb",
    "dominant_mag_bp_ge_1kb", "dominant_mag_bp_proportion_ge_1kb",
    "dominant_mag_drep_cluster", "dominant_mag_representative", "dominant_mag_taxonomy",
    "majority_taxonomic_rank_50pct", "majority_taxon_50pct",
    "majority_taxon_bp_ge_1kb", "majority_taxon_bp_proportion_ge_1kb",
)
VIRUS_COLUMNS = (
    "sample", "virus_id", "cluster_representative", "is_cluster_representative",
    "parent_segment", "graph_segment_found", "viral_length_original_bp",
    "viral_length_corrected_bp", "component_id", "parent_segment_has_self_link",
    "direct_graph_link_count", "direct_viral_viral_link_count", "direct_viral_mag_link_count",
    "parent_segment_mags", "parent_segment_mag_count", "linked_neighbor_mags",
    "linked_neighbor_mag_count", "multi_mag_ambiguity", "left_neighbors_ge_1kb",
    "left_viral_neighbors_ge_1kb", "left_mag_neighbors_ge_1kb",
    "left_unclassified_neighbors_ge_1kb", "right_neighbors_ge_1kb",
    "right_viral_neighbors_ge_1kb", "right_mag_neighbors_ge_1kb",
    "right_unclassified_neighbors_ge_1kb", "left_right_same_mag",
    "neighbor_deepest_shared_taxonomic_rank", "neighbor_deepest_shared_taxon",
    "neighbor_taxonomy_ambiguous", "component_majority_taxonomic_rank_50pct",
    "component_majority_taxon_50pct", "component_majority_taxon_bp_proportion_ge_1kb",
)
PAIR_COLUMNS = (
    "sample", "component_id", "votu1", "votu1_parent_segment", "votu1_representative",
    "votu1_is_representative", "votu1_link_end", "votu2", "votu2_parent_segment",
    "votu2_representative", "votu2_is_representative", "votu2_link_end",
    "same_parent_segment", "shortest_path_edge_count", "equally_short_path_count",
    "shortest_path_ambiguous", "canonical_path_segments", "intermediate_segment_count",
    "intermediate_bp", "intermediate_segments_ge_1kb", "intermediate_bp_ge_1kb",
    "intermediate_viral_segments_ge_1kb", "intermediate_viral_bp_ge_1kb",
    "intermediate_mag_segments_ge_1kb", "intermediate_mag_bp_ge_1kb",
    "intermediate_unclassified_segments_ge_1kb", "intermediate_unclassified_bp_ge_1kb",
    "intermediate_viral_mag_overlap_segments_ge_1kb",
    "intermediate_viral_mag_overlap_bp_ge_1kb", "intermediate_mags",
    "intermediate_mag_count", "multi_mag_ambiguity",
)


def fasta_ids(path):
    with open(path) as handle:
        for line in handle:
            if line.startswith(">"):
                identifier = line[1:].split()[0]
                if not identifier:
                    raise ValueError(f"Empty FASTA identifier in {path}")
                yield identifier


def segment_length(parts, path, line_number):
    if parts[2] != "*":
        return len(parts[2])
    for tag in parts[3:]:
        if tag.startswith("LN:i:"):
            return int(tag[5:])
    raise ValueError(f"Segment {parts[1]!r} has no sequence or LN tag in {path}:{line_number}")


def parse_gfa(path):
    lengths, raw_links = {}, []
    with open(path) as handle:
        for line_number, line in enumerate(handle, 1):
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if parts[0] == "S":
                if len(parts) < 3:
                    raise ValueError(f"Malformed S record in {path}:{line_number}")
                length = segment_length(parts, path, line_number)
                if parts[1] in lengths and lengths[parts[1]] != length:
                    raise ValueError(f"Conflicting lengths for GFA segment {parts[1]!r}")
                lengths[parts[1]] = length
            elif parts[0] == "L":
                if len(parts) < 6 or parts[2] not in {"+", "-"} or parts[4] not in {"+", "-"}:
                    raise ValueError(f"Malformed L record in {path}:{line_number}")
                raw_links.append((parts[1], parts[2], parts[3], parts[4]))
    if not lengths:
        raise ValueError(f"No segments found in GFA: {path}")
    adjacency = {name: set() for name in lengths}
    sides = {name: {"left": set(), "right": set()} for name in lengths}
    edges = set()
    for source, source_orientation, target, target_orientation in raw_links:
        if source not in lengths or target not in lengths:
            raise ValueError(f"GFA link refers to missing segment: {source!r} -> {target!r}")
        adjacency[source].add(target)
        adjacency[target].add(source)
        edges.add(tuple(sorted((source, target))))
        source_side = "right" if source_orientation == "+" else "left"
        target_side = "left" if target_orientation == "+" else "right"
        sides[source][source_side].add(target)
        sides[target][target_side].add(source)
    return lengths, adjacency, sides, edges


def connected_components(adjacency):
    component_by_node, members = {}, {}
    for seed in sorted(adjacency):
        if seed in component_by_node:
            continue
        queue, found = deque([seed]), set()
        while queue:
            node = queue.popleft()
            if node in found:
                continue
            found.add(node)
            queue.extend(sorted(adjacency[node] - found))
        component_id = min(found)
        members[component_id] = found
        component_by_node.update({node: component_id for node in found})
    return component_by_node, members


def raw_segment(identifier, sample):
    parent = identifier.split("|provirus", 1)[0]
    prefix = f"{sample}_"
    return parent[len(prefix):] if parent.startswith(prefix) else None


def read_viruses(path, sample):
    viral_nodes, records = set(), []
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"vOTU name", "Cluster representative", "Contig length (bp)", "Contig length post correction (bp)"}
        missing = required - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"Missing viral-statistics columns: {sorted(missing)}")
        for row in reader:
            virus_id = row["vOTU name"]
            node = raw_segment(virus_id, sample)
            if node is not None:
                viral_nodes.add(node)
                records.append({"virus_id": virus_id, "node": node, "row": row})
    return viral_nodes, sorted(records, key=lambda item: item["virus_id"])


def read_mag_statistics(path):
    result = {}
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        aliases = {"Name": "MAG name", "Taxonomy": "GTDB-Tk taxonomy",
                   "dRep_cluster": "dRep cluster", "Cluster_representative": "Cluster representative"}
        final_report = "Representation" in (reader.fieldnames or [])
        required = {"MAG name", "dRep cluster", "Cluster representative"}
        columns = {aliases.get(c, c) if final_report else c for c in (reader.fieldnames or [])}
        missing = required - columns
        if missing:
            raise ValueError(f"Missing MAG-statistics columns: {sorted(missing)}")
        for row in reader:
            if final_report:
                if row["Representation"] not in {"Representative", "Cluster_member"}:
                    continue
                row = {aliases.get(k, k): v for k, v in row.items()}
            if row["MAG name"] in result:
                raise ValueError(f"Duplicate MAG statistics for {row['MAG name']}")
            result[row["MAG name"]] = row
    return result


def read_mag_memberships(directory, sample, statistics):
    memberships = defaultdict(set)
    prefix = f"{sample}_"
    files = sorted(path for path in Path(directory).iterdir()
                   if path.is_file() and path.suffix.lower() in FASTA_SUFFIXES and path.stem.startswith(prefix))
    for path in files:
        mag = path.stem
        if mag not in statistics:
            raise ValueError(f"MAG {mag!r} is absent from MAG statistics")
        for identifier in fasta_ids(path):
            node = raw_segment(identifier, sample)
            if node is None:
                raise ValueError(f"Contig {identifier!r} in {mag} lacks sample prefix {sample!r}")
            memberships[node].add(mag)
    return memberships


def parse_taxonomy(text):
    result = {}
    for rank, item in zip(RANKS, (text or "").split(";")):
        value = item.strip()
        if not value or value.lower() == "unclassified" or value.endswith("__"):
            break
        result[rank] = value
    return result


def deepest_shared_taxonomy(left_mags, right_mags, statistics):
    best = None
    for left in sorted(left_mags):
        for right in sorted(right_mags):
            shared = []
            left_tax = parse_taxonomy(statistics[left].get("GTDB-Tk taxonomy", ""))
            right_tax = parse_taxonomy(statistics[right].get("GTDB-Tk taxonomy", ""))
            for rank in RANKS:
                if rank not in left_tax or left_tax.get(rank) != right_tax.get(rank):
                    break
                shared.append((rank, left_tax[rank]))
            if shared and (best is None or len(shared) > len(best)):
                best = shared
    return best[-1] if best else ("NA", "NA")


def proportion(numerator, denominator):
    return f"{numerator / denominator:.6f}" if denominator else "NA"


def joined(values):
    return ";".join(sorted(values)) if values else "NA"


def majority_taxonomy(nodes, lengths, memberships, statistics, denominator):
    """Return deepest taxon supported by >=50% of eligible component bp."""
    chosen = ("NA", "NA", 0, "NA")
    if not denominator:
        return chosen
    for rank in RANKS:
        bp_by_taxon = defaultdict(int)
        for node in nodes:
            taxa = {parse_taxonomy(statistics[mag].get("GTDB-Tk taxonomy", "")).get(rank)
                    for mag in memberships.get(node, set())}
            if len(taxa) == 1 and None not in taxa:
                bp_by_taxon[next(iter(taxa))] += lengths[node]
        qualifying = [(bp, taxon) for taxon, bp in bp_by_taxon.items() if bp / denominator >= 0.5]
        if qualifying:
            bp, taxon = min(qualifying, key=lambda item: (-item[0], item[1]))
            chosen = (rank, taxon, bp, proportion(bp, denominator))
    return chosen


def component_metrics(component, lengths, edges, viral_nodes, memberships, statistics, min_length):
    eligible = {node for node in component if lengths[node] >= min_length}
    total_bp = sum(lengths[node] for node in eligible)
    viral = eligible & viral_nodes
    mag = {node for node in eligible if memberships.get(node)}
    overlap, unclassified = viral & mag, eligible - viral - mag
    component_edges = {edge for edge in edges if edge[0] in component and edge[1] in component}
    vv = sum(edge[0] != edge[1] and edge[0] in viral_nodes and edge[1] in viral_nodes
             for edge in component_edges)
    vm = sum(edge[0] != edge[1] and
             ((edge[0] in viral_nodes and bool(memberships.get(edge[1]))) or
              (edge[1] in viral_nodes and bool(memberships.get(edge[0]))))
             for edge in component_edges)
    mags = set().union(*(memberships[node] for node in mag)) if mag else set()
    mag_bp, mag_segments = defaultdict(int), defaultdict(set)
    for node in mag:
        for name in memberships[node]:
            mag_bp[name] += lengths[node]
            mag_segments[name].add(node)
    dominant = min(mag_bp, key=lambda name: (-mag_bp[name], name)) if mag_bp else None
    dominant_stats = statistics.get(dominant, {})
    majority = majority_taxonomy(eligible, lengths, memberships, statistics, total_bp)
    clusters = {statistics[name]["dRep cluster"] for name in mags}
    ambiguous = len(mags) > 1 or any(len(memberships[node]) > 1 for node in mag)
    return {
        "graph_segment_count": len(component), "graph_bp": sum(lengths[node] for node in component),
        "graph_link_count": len(component_edges), "segments_ge_1kb": len(eligible), "bp_ge_1kb": total_bp,
        "viral_segments_ge_1kb": len(viral), "viral_bp_ge_1kb": sum(lengths[n] for n in viral),
        "viral_bp_proportion_ge_1kb": proportion(sum(lengths[n] for n in viral), total_bp),
        "mag_segments_ge_1kb": len(mag), "mag_bp_ge_1kb": sum(lengths[n] for n in mag),
        "mag_bp_proportion_ge_1kb": proportion(sum(lengths[n] for n in mag), total_bp),
        "unclassified_segments_ge_1kb": len(unclassified),
        "unclassified_bp_ge_1kb": sum(lengths[n] for n in unclassified),
        "unclassified_bp_proportion_ge_1kb": proportion(sum(lengths[n] for n in unclassified), total_bp),
        "viral_mag_overlap_segments_ge_1kb": len(overlap),
        "viral_mag_overlap_bp_ge_1kb": sum(lengths[n] for n in overlap),
        "viral_viral_link_count": vv, "viral_mag_link_count": vm, "mag_count": len(mags),
        "drep_cluster_count": len(clusters), "multi_mag_ambiguity": str(ambiguous).lower(),
        "dominant_mag": dominant or "NA", "dominant_mag_segments_ge_1kb": len(mag_segments.get(dominant, set())),
        "dominant_mag_bp_ge_1kb": mag_bp.get(dominant, 0),
        "dominant_mag_bp_proportion_ge_1kb": proportion(mag_bp.get(dominant, 0), total_bp),
        "dominant_mag_drep_cluster": dominant_stats.get("dRep cluster", "NA"),
        "dominant_mag_representative": dominant_stats.get("Cluster representative", "NA"),
        "dominant_mag_taxonomy": dominant_stats.get("GTDB-Tk taxonomy", "NA"),
        "majority_taxonomic_rank_50pct": majority[0], "majority_taxon_50pct": majority[1],
        "majority_taxon_bp_ge_1kb": majority[2], "majority_taxon_bp_proportion_ge_1kb": majority[3],
    }


def build_component_rows(sample, lengths, adjacency, edges, viral_nodes, memberships, statistics, min_length):
    _, components = connected_components(adjacency)
    return [{"sample": sample, "component_id": component_id,
             **component_metrics(component, lengths, edges, viral_nodes, memberships, statistics, min_length)}
            for component_id, component in sorted(components.items())]


def neighbor_summary(nodes, viral_nodes, memberships):
    viral = nodes & viral_nodes
    mag = {node for node in nodes if memberships.get(node)}
    unclassified = nodes - viral - mag
    mags = set().union(*(memberships[node] for node in mag)) if mag else set()
    return len(nodes), len(viral), len(mag), len(unclassified), mags


def build_virus_rows(sample, lengths, adjacency, sides, viral_nodes, records,
                     memberships, statistics, min_length, component_rows):
    component_by_node, components = connected_components(adjacency)
    metrics = {row["component_id"]: row for row in component_rows}
    rows = []
    for record in records:
        virus_id, node, viral_row = record["virus_id"], record["node"], record["row"]
        base = {
            "sample": sample, "virus_id": virus_id,
            "cluster_representative": viral_row["Cluster representative"],
            "is_cluster_representative": str(virus_id == viral_row["Cluster representative"]).lower(),
            "parent_segment": node, "graph_segment_found": str(node in lengths).lower(),
            "viral_length_original_bp": viral_row["Contig length (bp)"],
            "viral_length_corrected_bp": viral_row["Contig length post correction (bp)"],
        }
        if node not in lengths:
            rows.append({**{column: "NA" for column in VIRUS_COLUMNS}, **base})
            continue
        component_id = component_by_node[node]
        component_nodes = components[component_id]
        neighbors = adjacency[node] - {node}
        left_nodes = {n for n in sides[node]["left"] - {node} if lengths[n] >= min_length}
        right_nodes = {n for n in sides[node]["right"] - {node} if lengths[n] >= min_length}
        left = neighbor_summary(left_nodes, viral_nodes, memberships)
        right = neighbor_summary(right_nodes, viral_nodes, memberships)
        neighbor_mags = left[4] | right[4]
        shared_rank, shared_taxon = deepest_shared_taxonomy(left[4], right[4], statistics)
        same_mag = "NA" if not left[4] or not right[4] else str(bool(left[4] & right[4])).lower()
        parent_mags = memberships.get(node, set())
        component_mags = set().union(*(memberships.get(member, set()) for member in component_nodes))
        rows.append({
            **base, "component_id": component_id,
            "parent_segment_has_self_link": str(node in adjacency[node]).lower(),
            "direct_graph_link_count": len(neighbors),
            "direct_viral_viral_link_count": len(neighbors & viral_nodes),
            "direct_viral_mag_link_count": sum(bool(memberships.get(n)) for n in neighbors),
            "parent_segment_mags": joined(parent_mags), "parent_segment_mag_count": len(parent_mags),
            "linked_neighbor_mags": joined(neighbor_mags), "linked_neighbor_mag_count": len(neighbor_mags),
            "multi_mag_ambiguity": str(len(component_mags) > 1 or any(len(memberships.get(n, set())) > 1 for n in component_nodes)).lower(),
            "left_neighbors_ge_1kb": left[0], "left_viral_neighbors_ge_1kb": left[1],
            "left_mag_neighbors_ge_1kb": left[2], "left_unclassified_neighbors_ge_1kb": left[3],
            "right_neighbors_ge_1kb": right[0], "right_viral_neighbors_ge_1kb": right[1],
            "right_mag_neighbors_ge_1kb": right[2], "right_unclassified_neighbors_ge_1kb": right[3],
            "left_right_same_mag": same_mag,
            "neighbor_deepest_shared_taxonomic_rank": shared_rank,
            "neighbor_deepest_shared_taxon": shared_taxon,
            "neighbor_taxonomy_ambiguous": str(len(neighbor_mags) > 1).lower(),
            "component_majority_taxonomic_rank_50pct": metrics[component_id]["majority_taxonomic_rank_50pct"],
            "component_majority_taxon_50pct": metrics[component_id]["majority_taxon_50pct"],
            "component_majority_taxon_bp_proportion_ge_1kb": metrics[component_id]["majority_taxon_bp_proportion_ge_1kb"],
        })
    return rows


def shortest_paths_from(source, adjacency):
    distance, count, predecessor = {source: 0}, {source: 1}, {}
    queue = deque([source])
    while queue:
        node = queue.popleft()
        for neighbor in sorted(adjacency[node]):
            if neighbor == node:
                continue
            candidate = distance[node] + 1
            if neighbor not in distance:
                distance[neighbor], count[neighbor], predecessor[neighbor] = candidate, count[node], node
                queue.append(neighbor)
            elif distance[neighbor] == candidate:
                count[neighbor] += count[node]
                predecessor[neighbor] = min(predecessor[neighbor], node)
    return distance, count, predecessor


def canonical_path(source, target, predecessor):
    path = [target]
    while path[-1] != source:
        path.append(predecessor[path[-1]])
    return list(reversed(path))


def link_end(node, neighbor, sides):
    found = [side for side in ("left", "right") if neighbor in sides[node][side]]
    return ";".join(found) if found else "NA"


def build_pair_rows(sample, lengths, adjacency, sides, viral_nodes, records, memberships, min_length):
    component_by_node, _ = connected_components(adjacency)
    present = sorted({record["node"] for record in records if record["node"] in lengths})
    searches = {node: shortest_paths_from(node, adjacency) for node in present}
    rows = []
    for first, second in combinations(records, 2):
        first_id, second_id = first["virus_id"], second["virus_id"]
        first_node, second_node = first["node"], second["node"]
        if first_node not in lengths or second_node not in lengths:
            continue
        if component_by_node[first_node] != component_by_node[second_node]:
            continue
        same_parent = first_node == second_node
        if same_parent:
            path, path_count = [first_node], 1
        else:
            _, counts, predecessor = searches[first_node]
            path, path_count = canonical_path(first_node, second_node, predecessor), counts[second_node]
        intermediate = path[1:-1]
        eligible = {node for node in intermediate if lengths[node] >= min_length}
        viral = eligible & viral_nodes
        mag = {node for node in eligible if memberships.get(node)}
        overlap, unclassified = viral & mag, eligible - viral - mag
        mags = set().union(*(memberships[node] for node in mag)) if mag else set()
        ambiguous = len(mags) > 1 or any(len(memberships[node]) > 1 for node in mag)
        first_row, second_row = first["row"], second["row"]
        rows.append({
            "sample": sample, "component_id": component_by_node[first_node],
            "votu1": first_id, "votu1_parent_segment": first_node,
            "votu1_representative": first_row["Cluster representative"],
            "votu1_is_representative": str(first_id == first_row["Cluster representative"]).lower(),
            "votu1_link_end": "NA" if same_parent else link_end(first_node, path[1], sides),
            "votu2": second_id, "votu2_parent_segment": second_node,
            "votu2_representative": second_row["Cluster representative"],
            "votu2_is_representative": str(second_id == second_row["Cluster representative"]).lower(),
            "votu2_link_end": "NA" if same_parent else link_end(second_node, path[-2], sides),
            "same_parent_segment": str(same_parent).lower(),
            "shortest_path_edge_count": len(path) - 1, "equally_short_path_count": path_count,
            "shortest_path_ambiguous": str(path_count > 1).lower(),
            "canonical_path_segments": ";".join(path),
            "intermediate_segment_count": len(intermediate), "intermediate_bp": sum(lengths[n] for n in intermediate),
            "intermediate_segments_ge_1kb": len(eligible), "intermediate_bp_ge_1kb": sum(lengths[n] for n in eligible),
            "intermediate_viral_segments_ge_1kb": len(viral), "intermediate_viral_bp_ge_1kb": sum(lengths[n] for n in viral),
            "intermediate_mag_segments_ge_1kb": len(mag), "intermediate_mag_bp_ge_1kb": sum(lengths[n] for n in mag),
            "intermediate_unclassified_segments_ge_1kb": len(unclassified),
            "intermediate_unclassified_bp_ge_1kb": sum(lengths[n] for n in unclassified),
            "intermediate_viral_mag_overlap_segments_ge_1kb": len(overlap),
            "intermediate_viral_mag_overlap_bp_ge_1kb": sum(lengths[n] for n in overlap),
            "intermediate_mags": joined(mags), "intermediate_mag_count": len(mags),
            "multi_mag_ambiguity": str(ambiguous).lower(),
        })
    return rows


def write_rows(path, rows, columns):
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
    parser.add_argument("--components-output", required=True)
    parser.add_argument("--viruses-output", required=True)
    parser.add_argument("--pairs-output", required=True)
    args = parser.parse_args(argv)
    if args.min_length < 1:
        raise ValueError("--min-length must be positive")
    lengths, adjacency, sides, edges = parse_gfa(args.gfa)
    viral_nodes, records = read_viruses(args.viral_statistics, args.sample)
    statistics = read_mag_statistics(args.mag_statistics)
    memberships = read_mag_memberships(args.mag_directory, args.sample, statistics)
    component_rows = build_component_rows(
        args.sample, lengths, adjacency, edges, viral_nodes, memberships, statistics, args.min_length,
    )
    virus_rows = build_virus_rows(
        args.sample, lengths, adjacency, sides, viral_nodes, records,
        memberships, statistics, args.min_length, component_rows,
    )
    pair_rows = build_pair_rows(
        args.sample, lengths, adjacency, sides, viral_nodes, records, memberships, args.min_length,
    )
    write_rows(args.components_output, component_rows, COMPONENT_COLUMNS)
    write_rows(args.viruses_output, virus_rows, VIRUS_COLUMNS)
    write_rows(args.pairs_output, pair_rows, PAIR_COLUMNS)


if __name__ == "__main__":
    main()
