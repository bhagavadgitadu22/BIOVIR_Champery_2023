import csv
import gzip
import os
import random
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "workflow" / "scripts"


class UscgProcessingTests(unittest.TestCase):
    def test_zero_hits_summary_and_normalisation(self):
        with tempfile.TemporaryDirectory() as directory:
            tmp = Path(directory)
            tbl = tmp / "hits.tbl"
            tbl.write_text("# hmmsearch tblout\n# [ok]\n")
            hits = tmp / "best.tsv"
            counts = tmp / "counts_per_category_uscg_empty.tsv"
            catalog = tmp / "catalog.tsv"
            catalog.write_text("Gene\tCategory\tLength\n")
            summary = tmp / "summary.tsv"
            for script, arguments in [
                ("select_best_uscg_hits.py", ["--tblout", tbl, "--output", hits]),
                ("summarize_uscg_categories.py", ["--hits", catalog, "--output", counts, "--coverage"]),
                ("summarize_uscg_abundance.py", ["--output", summary, counts]),
            ]:
                subprocess.run([sys.executable, SCRIPTS / script, *arguments], check=True)
            with summary.open(newline="") as handle:
                row = next(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(row["Sample"], "empty")
            for column in ("MaxUSCG", "MeanUSCG", "MedianUSCG"):
                self.assertEqual(row[column], "NA")
            self.assertEqual(row["Observed_marker_categories"], "0")
            self.assertEqual(row["Multiple_reference_marker_categories"], "0")
            with summary.open("a") as handle:
                handle.write("normal\t4\t4\t4\t1\t0\t8\t1\nzero\t0\t0\t0\t1\t0\t0\t0\n")
            abundance = tmp / "abundance.tsv"
            abundance.write_text("Contig\tempty\tnormal\tzero\nv1\t8\t8\t8\nv2\t0\t0\t0\n")
            normalised = tmp / "normalised.tsv"
            subprocess.run([
                sys.executable, SCRIPTS / "abundance_normalisation.py",
                "--abundance", abundance, "--uscg", summary, "--output", normalised,
            ], check=True)
            self.assertEqual(normalised.read_text(),
                             "Contig\tempty\tnormal\tzero\nv1\tNA\t2.0\tNA\nv2\tNA\t0.0\tNA\n")

    def test_malformed_hits_still_fail(self):
        with tempfile.TemporaryDirectory() as directory:
            tmp = Path(directory)
            tbl = tmp / "hits.tbl"
            tbl.write_text("invalid row\n")
            result = subprocess.run([
                sys.executable, SCRIPTS / "select_best_uscg_hits.py",
                "--tblout", tbl, "--output", tmp / "best.tsv",
            ], capture_output=True, text=True)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("Malformed HMMER tblout", result.stderr)

    @unittest.skipUnless(all(shutil.which(tool) for tool in ("snakemake", "seqkit", "seqtk", "minimap2", "samtools")), "Mapping tools unavailable")
    def test_joint_checkpoint_maps_zero_hit_sample_and_rejects_empty_catalog(self):
        rules = (ROOT / "workflow/rules/5_coverage/2_uscg_abundances.smk").read_text()
        selection = rules.split("rule select_best_uscg_hits:", 1)[1]
        before_coverage, after_coverage = selection.split("rule coverm_count_marker:", 1)
        counts = after_coverage.split("# Validate the pooled reference", 1)[1]
        for populated in (True, False):
            with self.subTest(populated=populated), tempfile.TemporaryDirectory() as directory:
                tmp = Path(directory)
                (tmp / "scripts").symlink_to(SCRIPTS, target_is_directory=True)
                hmm, genes = tmp / "uscg/hmm", tmp / "proteins"
                hmm.mkdir(parents=True)
                genes.mkdir()
                rng = random.Random(42)
                sequence = "".join(rng.choices("ACGT", k=1000))
                for sample in ("empty", "normal"):
                    has_hits = populated and sample == "normal"
                    (hmm / f"uscg_hits_{sample}.tbl").write_text(
                        "gene1 - MarkerA - 1e-10 50.0\n" if has_hits else "# no hits\n")
                    (genes / f"genes_{sample}.fna").write_text(f">gene1\n{sequence}\n")
                    (genes / f"proteins_{sample}.faa").write_text(">gene1\nAAA\n")
                    if populated:
                        reads = tmp / "cutadapt"
                        reads.mkdir(exist_ok=True)
                        for end, dna in ((1, sequence[100:250]), (2, sequence[350:500].translate(str.maketrans("ACGT", "TGCA"))[::-1])):
                            with gzip.open(reads / f"{sample}_R{end}_cutadapt.fastq.gz", "wt") as handle:
                                handle.write(f"@pair\n{dna}\n+\n{'I' * len(dna)}\n")
                (tmp / "fixture.tsv").write_text("Contig\tSample Mean\tSample Read Count\tSample Covered Fraction\nuscg_000000000\t0.3\t2\t0.3\n")
                snakefile = tmp / "Snakefile"
                if shutil.which("coverm"):
                    coverage_rule = "rule coverm_count_marker:" + after_coverage.split("# Validate the pooled reference", 1)[0]
                else:
                    # Exercise the graph with a fixture when CoverM is not installed locally.
                    coverage_rule = (
                        "rule coverm_count_marker:\n"
                        "    input: bam=rules.minimap2_marker_mapping.output.bam, fixture='fixture.tsv'\n"
                        "    output: out='uscg/joint/coverm/uscg_coverm_{assembly}.out'\n"
                        "    shell: 'cp {input.fixture} {output.out}'\n"
                    )
                snakefile.write_text(
                    "import os\nRESULTS_DIR = ''\nENV_DIR = " + repr(str(ROOT / "envs")) + "\n"
                    "SAMPLES = ['empty', 'normal']\nconfig = {'minimap2': {'threads': 1}, 'coverm': {'threads': 1, 'min_read_identity': 90, 'min_read_coverage': 75}}\n"
                    "rule pyrodigal:\n    output: genes='proteins/genes_{assembly}.fna', proteins='proteins/proteins_{assembly}.faa'\n    shell: 'exit 99'\n"
                    "rule hmmsearch_uscg:\n    output: tbl='uscg/hmm/uscg_hits_{assembly}.tbl'\n    shell: 'exit 99'\n"
                    "rule select_best_uscg_hits:" + before_coverage +
                    coverage_rule + "# Validate the pooled reference" + counts
                )
                result = subprocess.run([
                    "snakemake", "--snakefile", str(snakefile), "--cores", "1", "uscg_abundance_per_sample.tsv",
                ], cwd=tmp, env={**os.environ, "XDG_CACHE_HOME": str(tmp / "cache")}, capture_output=True, text=True)
                if not populated:
                    self.assertNotEqual(result.returncode, 0)
                    self.assertIn("build_uscg_catalog", result.stdout + result.stderr)
                    log = (tmp / "logs/build_uscg_catalog.log").read_text()
                    self.assertIn("No USCG markers found in any sample", log)
                    self.assertFalse((tmp / "uscg/joint/catalog.fna").exists())
                    self.assertFalse((tmp / "uscg_abundance_per_sample.tsv").exists())
                    continue
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                with (tmp / "uscg_abundance_per_sample.tsv").open() as handle:
                    summaries = list(csv.DictReader(handle, delimiter="\t"))
                self.assertEqual(len(summaries), 2)
                if populated:
                    bam = tmp / "uscg/joint/minimap2/minimap2_empty_mapped_on_uscg.bam"
                    count = subprocess.check_output(["samtools", "view", "-c", str(bam)], text=True)
                    self.assertEqual(count.strip(), "2")
                    excluded = subprocess.check_output(["samtools", "view", "-c", "-f", "256", str(bam)], text=True)
                    self.assertEqual(excluded.strip(), "0")
                    self.assertEqual(summaries[0]["MedianUSCG"], "0.3")

    @unittest.skipUnless(shutil.which("seqkit"), "SeqKit unavailable")
    def test_catalog_exact_deduplication_preserves_categories_and_variants(self):
        with tempfile.TemporaryDirectory() as directory:
            tmp = Path(directory)
            for sample in ("a", "b"):
                (tmp / f"{sample}.tsv").write_text("Gene\tCategory\nshared\tMarkerA\nalias\tRibosomal_L24e\ncross\tMarkerB\nvariant\tMarkerA\n")
                (tmp / f"{sample}.fna").write_text(">shared\nACGTACGT\n>alias\nAAAACCCC\n>cross\nACGTACGT\n>variant\nACGTACGA\n")
            # Aliased marker categories must deduplicate together too.
            (tmp / "b.tsv").write_text((tmp / "b.tsv").read_text().replace("Ribosomal_L24e", "ribosomal_L24"))
            subprocess.run([
                sys.executable, SCRIPTS / "build_uscg_catalog.py", "--samples", "a", "b",
                "--hits", tmp / "a.tsv", tmp / "b.tsv", "--sequences", tmp / "a.fna", tmp / "b.fna",
                "--output", tmp / "catalog.fna", "--metadata", tmp / "catalog.tsv",
            ], check=True, capture_output=True)
            with (tmp / "catalog.tsv").open() as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(len(rows), 4)
            self.assertEqual(len({row["Gene"] for row in rows}), 4)
            self.assertEqual(sorted(row["Category"] for row in rows), ["MarkerA", "MarkerA", "MarkerB", "ribosomal_L24"])

    def test_distributed_coverage_is_additive_and_zero_categories_are_not_detected(self):
        with tempfile.TemporaryDirectory() as directory:
            tmp = Path(directory)
            metadata, coverm = tmp / "catalog.tsv", tmp / "coverage.tsv"
            metadata.write_text("Gene\tCategory\tLength\na\tMarkerA\t1000\nb\tMarkerA\t1000\nc\tMarkerB\t1000\n")
            coverm.write_text("Contig\tSample Mean\tSample Read Count\tSample Covered Fraction\na\t3\t30\t0.5\nb\t7\t70\t0.9\nc\t0\t0\t0\n")
            counts = tmp / "counts_per_category_uscg_sample.tsv"
            summary = tmp / "summary.tsv"
            subprocess.run([
                sys.executable, SCRIPTS / "summarize_uscg_categories.py", "--hits", metadata,
                "--coverage", coverm, "--output", counts,
            ], check=True)
            subprocess.run([
                sys.executable, SCRIPTS / "summarize_uscg_abundance.py", "--output", summary, counts,
            ], check=True)
            with summary.open() as handle:
                row = next(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(row["MedianUSCG"], "10.0")
            self.assertEqual(row["Observed_marker_categories"], "1")
            self.assertEqual(row["Mapped_marker_reads"], "100")
            self.assertAlmostEqual(float(row["Catalog_breadth"]), 1400 / 3000)
            # A populated catalog with no mapped reads still has unavailable normalization.
            coverm.write_text("Contig\tSample Mean\tSample Read Count\tSample Covered Fraction\na\t0\t0\t0\nb\t0\t0\t0\nc\t0\t0\t0\n")
            subprocess.run([
                sys.executable, SCRIPTS / "summarize_uscg_categories.py", "--hits", metadata,
                "--coverage", coverm, "--output", counts,
            ], check=True)
            subprocess.run([
                sys.executable, SCRIPTS / "summarize_uscg_abundance.py", "--output", summary, counts,
            ], check=True)
            with summary.open() as handle:
                row = next(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(row["MedianUSCG"], "NA")
            self.assertEqual(row["Observed_marker_categories"], "0")

    def test_best_hit_category_counts_and_summary(self):
        with tempfile.TemporaryDirectory() as directory:
            tmp = Path(directory)
            tbl = tmp / "hits.tbl"
            tbl.write_text(
                "# hmmsearch tblout\n"
                "gene1 - MarkerB - 1e-20 40.0 0.0 1e-20 40.0 0.0 1 1 1 1 1 1 1 1 desc\n"
                "gene1 - MarkerA - 1e-10 50.0 0.0 1e-10 50.0 0.0 1 1 1 1 1 1 1 1 desc\n"
                "gene2 - MarkerA - 1e-12 45.0 0.0 1e-12 45.0 0.0 1 1 1 1 1 1 1 1 desc\n"
                "gene3 - MarkerC - 1e-08 30.0 0.0 1e-08 30.0 0.0 1 1 1 1 1 1 1 1 desc\n"
            )
            hits = tmp / "best.tsv"
            subprocess.run([
                sys.executable, SCRIPTS / "select_best_uscg_hits.py",
                "--tblout", tbl, "--output", hits,
            ], check=True)
            with hits.open(newline="") as handle:
                selected = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(
                [(row["Gene"], row["Category"]) for row in selected],
                [("gene1", "MarkerA"), ("gene2", "MarkerA"), ("gene3", "MarkerC")],
            )

            coverm = tmp / "coverage.tsv"
            coverm.write_text("Contig\tSample Mean\tSample Read Count\tSample Covered Fraction\ngene1\t2\t20\t1\ngene2\t4\t40\t0.5\ngene3\t9\t90\t0.75\n")
            metadata = tmp / "catalog.tsv"
            metadata.write_text("Gene\tCategory\tLength\ngene1\tMarkerA\t100\ngene2\tMarkerA\t100\ngene3\tMarkerC\t100\n")
            counts = tmp / "counts_per_category_uscg_sample.tsv"
            subprocess.run([
                sys.executable, SCRIPTS / "summarize_uscg_categories.py",
                "--hits", metadata, "--coverage", coverm, "--output", counts,
            ], check=True)
            summary = tmp / "summary.tsv"
            subprocess.run([
                sys.executable, SCRIPTS / "summarize_uscg_abundance.py",
                "--output", summary, counts,
            ], check=True)
            with summary.open(newline="") as handle:
                row = next(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(row["Observed_marker_categories"], "2")
            self.assertEqual(row["Multiple_reference_marker_categories"], "1")
            self.assertEqual(float(row["MedianUSCG"]), 7.5)


if __name__ == "__main__":
    unittest.main()
