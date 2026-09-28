import csv
import importlib.util
import runpy
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace


ROOT = Path(__file__).parents[1]
SPLIT_SCRIPT = ROOT / "workflow" / "scripts" / "split_fasta_shards.py"
COMBINE_SCRIPT = ROOT / "workflow" / "scripts" / "combine_defensefinder_shards.py"
SPEC = importlib.util.spec_from_file_location("combine_defensefinder_shards", COMBINE_SCRIPT)
COMBINE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(COMBINE)


class DefenseFinderShardingTests(unittest.TestCase):
    def test_split_creates_100_nonempty_balanced_shards_without_id_loss(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            proteins = root / "proteins.faa"
            gff = root / "proteins.gff"
            expected = set()
            with proteins.open("w") as fasta, gff.open("w") as annotations:
                annotations.write("##gff-version 3\n")
                for contig_index in range(205):
                    for protein_index in range(2):
                        identifier = f"protein_{contig_index}_CDS_{protein_index}"
                        expected.add(identifier)
                        fasta.write(f">{identifier}\n{'A' * (10 + contig_index % 17)}\n")
                        annotations.write(
                            f"contig_{contig_index}\tPharokka\tCDS\t1\t10\t.\t+\t0\tID={identifier};locus_tag={identifier}\n"
                        )
            output = root / "shards"
            snakemake = SimpleNamespace(
                input=SimpleNamespace(proteins=proteins, gff=gff),
                output=SimpleNamespace(shards=output),
                params=SimpleNamespace(shard_count=100),
            )
            runpy.run_path(str(SPLIT_SCRIPT), init_globals={"snakemake": snakemake})
            shard_files = sorted(output.glob("*.faa"))
            self.assertEqual(len(shard_files), 100)
            identifiers = []
            shard_by_protein = {}
            for path in shard_files:
                ids = [line[1:].strip() for line in path.read_text().splitlines() if line.startswith(">")]
                self.assertTrue(ids)
                identifiers.extend(ids)
                shard_by_protein.update({identifier: path.name for identifier in ids})
            self.assertEqual(set(identifiers), expected)
            self.assertEqual(len(identifiers), 410)
            for contig_index in range(205):
                self.assertEqual(
                    shard_by_protein[f"protein_{contig_index}_CDS_0"],
                    shard_by_protein[f"protein_{contig_index}_CDS_1"],
                )
            self.assertEqual(len((output / "manifest.tsv").read_text().splitlines()), 101)

    def test_multiple_mag_fastas_are_balanced_without_splitting_mags(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            proteins = []
            for index in range(200):
                path = root / f"mag_{index}.faa"
                path.write_text(
                    f">mag_{index}_CDS_000001\n{'A' * (200 - index)}\n"
                    f">mag_{index}_CDS_000002\nAA\n"
                )
                proteins.append(path)
            output = root / "shards"
            snakemake = SimpleNamespace(
                input=SimpleNamespace(proteins=proteins),
                output=SimpleNamespace(shards=output),
                params=SimpleNamespace(shard_count=100),
            )
            runpy.run_path(str(SPLIT_SCRIPT), init_globals={"snakemake": snakemake})
            with (output / "manifest.tsv").open() as handle:
                manifest = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(len(manifest), 100)
            self.assertEqual({int(row["residues"]) for row in manifest}, {205})
            seen = set()
            for path in output.glob("*.faa"):
                ids = [line[1:] for line in path.read_text().splitlines() if line.startswith(">")]
                self.assertEqual(len(ids), 4)
                for identifier in ids:
                    mag = identifier.rsplit("_CDS_", 1)[0]
                    self.assertIn(f"{mag}_CDS_000001", ids)
                    self.assertIn(f"{mag}_CDS_000002", ids)
                    self.assertNotIn(identifier, seen)
                    seen.add(identifier)
            self.assertEqual(len(seen), 400)

    def test_merge_preserves_native_system_ids(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            paths = []
            for chunk in ("000", "001"):
                shard = root / chunk
                shard.mkdir()
                path = shard / f"{chunk}_defense_finder_genes.tsv"
                with path.open("w", newline="") as handle:
                    writer = csv.DictWriter(handle, fieldnames=("hit_id", "sys_id"), delimiter="\t")
                    writer.writeheader()
                    writer.writerow({"hit_id": f"protein_{chunk}", "sys_id": f"contig_{chunk}_system_1"})
                paths.append(path)
            output = root / "combined.tsv"
            COMBINE.stage_combined(paths, output).replace(output)
            with output.open(newline="") as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(list(rows[0]), ["hit_id", "sys_id"])
            self.assertEqual(
                [row["sys_id"] for row in rows],
                ["contig_000_system_1", "contig_001_system_1"],
            )

    def test_merge_rejects_a_system_id_reused_across_shards(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            paths = []
            for chunk in ("000", "001"):
                shard = root / chunk
                shard.mkdir()
                path = shard / f"{chunk}_defense_finder_systems.tsv"
                with path.open("w", newline="") as handle:
                    writer = csv.DictWriter(handle, fieldnames=("sys_id", "type"), delimiter="\t")
                    writer.writeheader()
                    writer.writerow({"sys_id": "duplicated_system", "type": "RM"})
                paths.append(path)
            with self.assertRaisesRegex(ValueError, "occurs in shards 000 and 001"):
                COMBINE.stage_combined(paths, root / "combined.tsv")


if __name__ == "__main__":
    unittest.main()
