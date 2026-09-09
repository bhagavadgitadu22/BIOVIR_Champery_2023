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


class GfaPatternReportTests(unittest.TestCase):
    def test_oriented_links_components_and_short_bridge(self):
        with tempfile.TemporaryDirectory() as directory:
            gfa = Path(directory) / "graph.gfa"
            gfa.write_text(
                "S\tv\t" + "A" * 1200 + "\n"
                "S\tleft\t" + "C" * 1100 + "\n"
                "S\tright\t" + "G" * 1300 + "\n"
                "S\tshort\t" + "T" * 100 + "\n"
                "S\tremote\t*\tLN:i:1400\n"
                "L\tleft\t+\tv\t+\t0M\n"
                "L\tv\t+\tright\t+\t0M\n"
                "L\tright\t+\tshort\t+\t0M\n"
                "L\tshort\t+\tremote\t+\t0M\n"
            )
            lengths, adjacency, sides = MODULE.parse_gfa(gfa)
            self.assertEqual(sides["v"]["left"], {"left"})
            self.assertEqual(sides["v"]["right"], {"right"})
            component_by_node, components = MODULE.connected_components(adjacency)
            self.assertIn("remote", components[component_by_node["v"]])
            self.assertEqual(lengths["remote"], 1400)

    def test_provirus_mapping_and_report_metrics(self):
        lengths = {"v": 1200, "left": 1100, "right": 1300, "short": 100, "remote": 1400}
        adjacency = {
            "v": {"left", "right"}, "left": {"v"}, "right": {"v", "short"},
            "short": {"right", "remote"}, "remote": {"short"},
        }
        sides = {node: {"left": set(), "right": set()} for node in lengths}
        sides["v"] = {"left": {"left"}, "right": {"right"}}
        viral_nodes = {"v"}
        representatives = [(
            "S_v|provirus_2_1100", "v",
            {"Contig length (bp)": "1099", "Contig length post correction (bp)": "1000"},
        )]
        memberships = defaultdict(set, {"left": {"S__mag1"}, "right": {"S__mag1"}, "remote": {"S__mag2"}})
        stats = {
            "S__mag1": {
                "GTDB-Tk taxonomy": "d__Bacteria;p__P;c__C;o__O;f__F;g__G;s__one",
                "dRep cluster": "1", "Cluster representative": "S__mag1",
            },
            "S__mag2": {
                "GTDB-Tk taxonomy": "d__Bacteria;p__P;c__C;o__Other;f__;g__;s__",
                "dRep cluster": "2", "Cluster representative": "S__mag2",
            },
        }
        rows = MODULE.build_rows(
            "S", lengths, adjacency, sides, viral_nodes, representatives,
            memberships, stats, 1000,
        )
        row = rows[0]
        self.assertEqual(row["component_members_ge_1kb"], 4)
        self.assertEqual(row["component_bp_ge_1kb"], 5000)
        self.assertEqual(row["viral_contigs_ge_1kb"], 1)
        self.assertEqual(row["mag_count"], 2)
        self.assertEqual(row["dominant_mag"], "S__mag1")
        self.assertEqual(row["left_right_same_mag"], "true")
        self.assertEqual(row["deepest_shared_taxonomic_rank"], "species")
        self.assertEqual(MODULE.raw_segment("S_v|provirus_2_1100", "S"), "v")

    def test_missing_graph_segment_is_retained(self):
        lengths = {"present": 1000}
        adjacency = {"present": set()}
        sides = {"present": {"left": set(), "right": set()}}
        reps = [("S_missing", "missing", {"Contig length (bp)": "1000", "Contig length post correction (bp)": "900"})]
        row = MODULE.build_rows("S", lengths, adjacency, sides, {"missing"}, reps, defaultdict(set), {}, 1000)[0]
        self.assertEqual(row["graph_segment_found"], "false")
        self.assertEqual(row["component_id"], "NA")

    def test_duplicate_reciprocal_links_and_self_loop_are_deduplicated(self):
        with tempfile.TemporaryDirectory() as directory:
            gfa = Path(directory) / "graph.gfa"
            gfa.write_text(
                "S\ta\tAAAA\nS\tb\tCCCC\n"
                "L\ta\t+\tb\t+\t0M\nL\ta\t+\tb\t+\t0M\n"
                "L\tb\t-\ta\t-\t0M\nL\ta\t+\ta\t+\t0M\n"
            )
            _, adjacency, sides = MODULE.parse_gfa(gfa)
            self.assertEqual(adjacency["a"], {"a", "b"})
            self.assertEqual(sides["a"]["right"], {"a", "b"})

    def test_missing_taxonomy_and_multi_mag_assignment_are_explicit(self):
        stats = {
            "m1": {"GTDB-Tk taxonomy": "Unclassified", "dRep cluster": "1", "Cluster representative": "m1"},
            "m2": {"GTDB-Tk taxonomy": "d__Bacteria;p__P", "dRep cluster": "2", "Cluster representative": "m2"},
        }
        self.assertEqual(MODULE.deepest_shared_taxonomy({"m1"}, {"m2"}, stats), ("none", "none"))
        lengths = {"v": 1000, "n": 1000}
        adjacency = {"v": {"n"}, "n": {"v"}}
        sides = {"v": {"left": {"n"}, "right": set()}, "n": {"left": set(), "right": {"v"}}}
        memberships = defaultdict(set, {"n": {"m1", "m2"}})
        reps = [("S_v", "v", {"Contig length (bp)": "1000", "Contig length post correction (bp)": "1000"})]
        row = MODULE.build_rows("S", lengths, adjacency, sides, {"v"}, reps, memberships, stats, 1000)[0]
        self.assertEqual(row["multi_mag_assignment_in_component"], "true")
        self.assertEqual(row["neighbor_taxonomy_ambiguous"], "true")

    def test_linked_votus_are_expanded_annotated_and_deduplicated(self):
        adjacency = {"a": {"b"}, "b": {"a"}}
        votus = {
            "a": [("S_a", "S_rep_a"), ("S_a|provirus_1_900", "S_rep_p")],
            "b": [("S_b", "S_rep_b")],
        }
        rows = MODULE.build_link_rows(adjacency, votus)
        self.assertEqual(rows, [
            {"votu1_representative": "S_rep_a", "votu2_representative": "S_rep_b", "votu1": "S_a", "votu2": "S_b"},
            {"votu1_representative": "S_rep_p", "votu2_representative": "S_rep_b", "votu1": "S_a|provirus_1_900", "votu2": "S_b"},
        ])

    def test_full_cli_writes_header_for_sample_without_representatives(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            (root / "graph.gfa").write_text("S\tnode\t" + "A" * 1000 + "\n")
            with (root / "viruses.tsv").open("w", newline="") as handle:
                writer = csv.DictWriter(handle, fieldnames=["vOTU name", "Cluster representative", "Contig length (bp)", "Contig length post correction (bp)"], delimiter="\t")
                writer.writeheader()
                writer.writerow({"vOTU name": "OTHER_node", "Cluster representative": "OTHER_node", "Contig length (bp)": 1000, "Contig length post correction (bp)": 1000})
            with (root / "mags.tsv").open("w", newline="") as handle:
                writer = csv.DictWriter(handle, fieldnames=["MAG name", "GTDB-Tk taxonomy", "dRep cluster", "Cluster representative"], delimiter="\t")
                writer.writeheader()
            (root / "mags").mkdir()
            output = root / "out.tsv"
            links_output = root / "links.tsv"
            MODULE.main(["--gfa", str(root / "graph.gfa"), "--viral-statistics", str(root / "viruses.tsv"), "--mag-directory", str(root / "mags"), "--mag-statistics", str(root / "mags.tsv"), "--sample", "S", "--output", str(output), "--links-output", str(links_output)])
            self.assertEqual(len(output.read_text().splitlines()), 1)
            self.assertEqual(len(links_output.read_text().splitlines()), 1)


if __name__ == "__main__":
    unittest.main()
