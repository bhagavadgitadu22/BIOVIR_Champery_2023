import csv
import importlib.util
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

from Bio import SeqIO


def load(name):
    path = Path(__file__).parents[1] / "workflow" / "scripts" / f"{name}.py"
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


SPLIT = load("split_iphop_shards")
COMBINE = load("combine_iphop_shards")


class IphopShardingTests(unittest.TestCase):
    def test_balanced_split_preserves_sequences_and_descriptions(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            source = root / "viruses.fa"
            source.write_text("".join(f">virus_{i} description\n{'AC' * (200 - i)}\n" for i in range(200)))
            SPLIT.split(source, root / "shards")
            paths = sorted((root / "shards").glob("*.fa"))
            self.assertEqual(len(paths), 100)
            observed = {}
            sizes = []
            for path in paths:
                records = list(SeqIO.parse(path, "fasta"))
                self.assertTrue(records)
                sizes.append(sum(len(r.seq) for r in records))
                for record in records:
                    self.assertNotIn(record.id, observed)
                    observed[record.id] = (record.description, str(record.seq))
            expected = {r.id: (r.description, str(r.seq)) for r in SeqIO.parse(source, "fasta")}
            self.assertEqual(observed, expected)
            self.assertEqual(set(sizes), {402})
            SPLIT.split(source, root / "again")
            for path in (root / "shards").iterdir():
                self.assertEqual(path.read_bytes(), (root / "again" / path.name).read_bytes())

    def test_small_input_uses_nonempty_shards_and_rejects_duplicates(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            source = root / "viruses.fa"
            source.write_text(">a\nAC\n>b\nGT\n")
            SPLIT.split(source, root / "shards")
            self.assertEqual(len(list((root / "shards").glob("*.fa"))), 2)
            source.write_text(">a\nAC\n>a\nGT\n")
            with self.assertRaises(ValueError):
                SPLIT.split(source, root / "shards")

    def test_merge_handles_quoted_fields_multiple_hits_and_header_only_shards(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            paths = [root / f"{i}.csv" for i in range(3)]
            paths[0].write_text('Virus,Host,Score\nv1,"host, one",95\nv1,host_two,92\n')
            paths[1].write_text('Virus,Host,Score\n')
            paths[2].write_text('Virus,Host,Score\nv2,host_three,94\n')
            output = root / "merged.csv"
            staged = COMBINE.stage_combined(paths, output)
            with staged.open(newline="") as handle:
                rows = list(csv.reader(handle))
            self.assertEqual(len(rows), 4)
            self.assertEqual(rows[1], ["v1", "host, one", "95"])
            staged.unlink()

    def test_schema_failure_preserves_existing_outputs(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            good = root / "good.csv"
            bad = root / "bad.csv"
            good.write_text("Virus,Host\nv1,h1\n")
            bad.write_text("Wrong,Columns\n")
            outputs = SimpleNamespace(genus=root / "genus.csv", genome=root / "genome.csv")
            outputs.genus.write_text("previous genus")
            outputs.genome.write_text("previous genome")
            with self.assertRaises(ValueError):
                COMBINE.combine(SimpleNamespace(genus=[good], genome=[good, bad]), outputs)
            self.assertEqual(outputs.genus.read_text(), "previous genus")
            self.assertEqual(outputs.genome.read_text(), "previous genome")


if __name__ == "__main__":
    unittest.main()
