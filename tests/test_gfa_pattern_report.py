import csv
import importlib.util
import tempfile
import unittest
from collections import defaultdict
from pathlib import Path


SCRIPT = Path(__file__).parents[1] / "workflow" / "scripts" / "gfa_pattern_report.py"
SPEC = importlib.util.spec_from_file_location("gfa_pattern_report", SCRIPT)
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


def viral_record(identifier, representative=None, length="1000"):
    return {
        "virus_id": identifier,
        "node": identifier.split("_", 1)[1].split("|provirus", 1)[0],
        "row": {
            "Cluster representative": representative or identifier,
            "Contig length (bp)": length,
            "Contig length post correction (bp)": length,
        },
    }


class GfaPatternReportTests(unittest.TestCase):
    def test_parse_gfa_deduplicates_edges_and_preserves_oriented_ends(self):
        with tempfile.TemporaryDirectory() as directory:
            gfa = Path(directory) / "graph.gfa"
            gfa.write_text(
                "S\ta\tAAAA\nS\tb\t*\tLN:i:8\n"
                "L\ta\t+\tb\t+\t0M\nL\ta\t+\tb\t+\t0M\n"
                "L\tb\t-\ta\t-\t0M\nL\ta\t+\ta\t+\t0M\n"
            )
            lengths, adjacency, sides, edges = MODULE.parse_gfa(gfa)
            self.assertEqual(lengths["b"], 8)
            self.assertEqual(edges, {("a", "a"), ("a", "b")})
            self.assertEqual(adjacency["a"], {"a", "b"})
            self.assertEqual(sides["a"]["right"], {"a", "b"})

    def test_component_report_includes_isolated_and_virus_free_components(self):
        lengths = {"v": 1200, "m": 1800, "short": 100, "isolated": 700}
        adjacency = {"v": {"short"}, "short": {"v", "m"}, "m": {"short"}, "isolated": set()}
        edges = {("short", "v"), ("m", "short")}
        memberships = defaultdict(set, {"m": {"S__mag1"}})
        stats = {"S__mag1": {
            "GTDB-Tk taxonomy": "d__Bacteria;p__P;c__C;o__O;f__F;g__G;s__one",
            "dRep cluster": "1", "Cluster representative": "S__mag1",
        }}
        rows = MODULE.build_component_rows(
            "S", lengths, adjacency, edges, {"v"}, memberships, stats, 1000,
        )
        self.assertEqual(len(rows), 2)
        connected = next(row for row in rows if row["graph_segment_count"] == 3)
        self.assertEqual(connected["segments_ge_1kb"], 2)
        self.assertEqual(connected["bp_ge_1kb"], 3000)
        self.assertEqual(connected["dominant_mag"], "S__mag1")
        isolated = next(row for row in rows if row["component_id"] == "isolated")
        self.assertEqual(isolated["segments_ge_1kb"], 0)

    def test_majority_taxonomy_counts_multiassigned_segment_once_when_agreed(self):
        lengths = {"m": 1000, "u": 500}
        memberships = defaultdict(set, {"m": {"m1", "m2"}})
        stats = {
            "m1": {"GTDB-Tk taxonomy": "d__Bacteria;p__P", "dRep cluster": "1", "Cluster representative": "m1"},
            "m2": {"GTDB-Tk taxonomy": "d__Bacteria;p__P", "dRep cluster": "2", "Cluster representative": "m2"},
        }
        self.assertEqual(
            MODULE.majority_taxonomy({"m", "u"}, lengths, memberships, stats, 1500),
            ("phylum", "p__P", 1000, "0.666667"),
        )
        stats["m2"]["GTDB-Tk taxonomy"] = "d__Bacteria;p__Q"
        self.assertEqual(
            MODULE.majority_taxonomy({"m", "u"}, lengths, memberships, stats, 1500),
            ("domain", "d__Bacteria", 1000, "0.666667"),
        )

    def test_per_virus_report_keeps_nonrepresentatives_and_missing_segments(self):
        lengths = {"v": 1200, "left": 1100, "right": 1300}
        adjacency = {"v": {"v", "left", "right"}, "left": {"v"}, "right": {"v"}}
        sides = {
            "v": {"left": {"left"}, "right": {"v", "right"}},
            "left": {"left": set(), "right": {"v"}},
            "right": {"left": {"v"}, "right": set()},
        }
        edges = {("v", "v"), ("left", "v"), ("right", "v")}
        memberships = defaultdict(set, {"left": {"m1"}, "right": {"m1"}})
        stats = {"m1": {
            "GTDB-Tk taxonomy": "d__Bacteria;p__P;c__C", "dRep cluster": "1",
            "Cluster representative": "m1",
        }}
        records = [viral_record("S_v", "S_rep"), viral_record("S_missing", "S_rep")]
        components = MODULE.build_component_rows("S", lengths, adjacency, edges, {"v", "missing"}, memberships, stats, 1000)
        rows = MODULE.build_virus_rows(
            "S", lengths, adjacency, sides, {"v", "missing"}, records,
            memberships, stats, 1000, components,
        )
        present = next(row for row in rows if row["virus_id"] == "S_v")
        self.assertEqual(present["is_cluster_representative"], "false")
        self.assertEqual(present["parent_segment_has_self_link"], "true")
        self.assertEqual(present["direct_graph_link_count"], 2)
        self.assertEqual(present["neighbor_deepest_shared_taxonomic_rank"], "class")
        missing = next(row for row in rows if row["virus_id"] == "S_missing")
        self.assertEqual(missing["graph_segment_found"], "false")
        self.assertEqual(missing["component_id"], "NA")

    def test_pair_report_uses_shortest_path_and_reports_equal_paths(self):
        lengths = {node: 1000 for node in ("a", "b", "c", "d")}
        adjacency = {"a": {"b", "c"}, "b": {"a", "d"}, "c": {"a", "d"}, "d": {"b", "c"}}
        sides = {
            "a": {"left": set(), "right": {"b", "c"}},
            "b": {"left": {"a"}, "right": {"d"}},
            "c": {"left": {"a"}, "right": {"d"}},
            "d": {"left": {"b", "c"}, "right": set()},
        }
        memberships = defaultdict(set, {"b": {"m1"}})
        rows = MODULE.build_pair_rows(
            "S", lengths, adjacency, sides, {"a", "d"},
            [viral_record("S_a"), viral_record("S_d")], memberships, 1000,
        )
        self.assertEqual(len(rows), 1)
        row = rows[0]
        self.assertEqual(row["shortest_path_edge_count"], 2)
        self.assertEqual(row["equally_short_path_count"], 2)
        self.assertEqual(row["shortest_path_ambiguous"], "true")
        self.assertEqual(row["canonical_path_segments"], "a;b;d")
        self.assertEqual(row["intermediate_mag_segments_ge_1kb"], 1)
        self.assertEqual(row["votu1_link_end"], "right")
        self.assertEqual(row["votu2_link_end"], "left")

    def test_pair_report_flags_distinct_votus_on_same_parent(self):
        lengths, adjacency = {"a": 1000}, {"a": set()}
        sides = {"a": {"left": set(), "right": set()}}
        records = [viral_record("S_a"), viral_record("S_a|provirus_1_900")]
        row = MODULE.build_pair_rows(
            "S", lengths, adjacency, sides, {"a"}, records, defaultdict(set), 1000,
        )[0]
        self.assertEqual(row["same_parent_segment"], "true")
        self.assertEqual(row["shortest_path_edge_count"], 0)
        self.assertEqual(row["votu1_link_end"], "NA")

    def test_full_cli_writes_all_headers_without_sample_viruses(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            (root / "graph.gfa").write_text("S\tnode\t" + "A" * 1000 + "\n")
            with (root / "viruses.tsv").open("w", newline="") as handle:
                writer = csv.DictWriter(handle, fieldnames=["vOTU name", "Cluster representative", "Contig length (bp)", "Contig length post correction (bp)"], delimiter="\t")
                writer.writeheader()
                writer.writerow({"vOTU name": "OTHER_node", "Cluster representative": "OTHER_node", "Contig length (bp)": 1000, "Contig length post correction (bp)": 1000})
            with (root / "mags.tsv").open("w", newline="") as handle:
                csv.DictWriter(handle, fieldnames=["MAG name", "GTDB-Tk taxonomy", "dRep cluster", "Cluster representative"], delimiter="\t").writeheader()
            (root / "mags").mkdir()
            outputs = [root / name for name in ("components.tsv", "viruses-out.tsv", "pairs.tsv")]
            MODULE.main([
                "--gfa", str(root / "graph.gfa"), "--viral-statistics", str(root / "viruses.tsv"),
                "--mag-directory", str(root / "mags"), "--mag-statistics", str(root / "mags.tsv"),
                "--sample", "S", "--components-output", str(outputs[0]),
                "--viruses-output", str(outputs[1]), "--pairs-output", str(outputs[2]),
            ])
            self.assertEqual(len(outputs[0].read_text().splitlines()), 2)
            self.assertEqual(len(outputs[1].read_text().splitlines()), 1)
            self.assertEqual(len(outputs[2].read_text().splitlines()), 1)


if __name__ == "__main__":
    unittest.main()
