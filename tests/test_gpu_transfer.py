"""Exercise the transfer boundary with no reads or upstream results available."""

import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[1]


@unittest.skipUnless(shutil.which("snakemake") and shutil.which("rsync"),
                     "requires Snakemake and rsync")
class GpuTransferTests(unittest.TestCase):
    def test_viral_transfer_and_gpu_dag_without_reads(self):
        self.check_viral_transfer(external_samples=False)

    def test_external_sample_table_is_staged(self):
        self.check_viral_transfer(external_samples=True)

    def check_viral_transfer(self, external_samples):
        with tempfile.TemporaryDirectory() as directory:
            tmp = Path(directory)
            for folder in ("workflow", "config", "envs"):
                shutil.copytree(ROOT / folder, tmp / folder,
                                ignore=shutil.ignore_patterns("__pycache__"))
            cpu, gpu = tmp / "cpu", tmp / "gpu"
            cpu.mkdir()
            gpu.mkdir()
            samples = (tmp if external_samples else cpu) / "samples.tsv"
            groups = tmp / "missing_binning_groups.tsv"
            samples.write_text("SampleA\t/no/raw/reads/SampleA_R1.fastq.gz\n")
            sample_relative = ("transfer/metadata/samples.tsv" if external_samples
                               else "samples.tsv")
            payload = {
                "viruses/final_set_virus/all_viruses_circularity_fixed/"
                "circular_viruses_dereplicated.fasta": ">virus\nACGT\n",
                "viruses/protein_annotation/pharokka/prodigal-gv.faa":
                ">protein\nMKT\n",
            }
            for name, content in payload.items():
                path = cpu / name
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_text(content)

            def run(args, cwd=tmp / "workflow"):
                result = subprocess.run(
                    args, cwd=cwd, text=True, stdout=subprocess.PIPE,
                    stderr=subprocess.STDOUT,
                    env=dict(os.environ, XDG_CACHE_HOME=str(tmp / "cache")),
                )
                self.assertEqual(result.returncode, 0, result.stdout)
                return result.stdout

            run(["snakemake", "prepare_gpu_transfer_viruses", "--cores", "1",
                 "--config", f"results_dir={cpu}", f"samples_file={samples}",
                 f"binning_file={groups}"])
            run(["rsync", "-av",
                 f"--files-from={cpu}/transfer/to_gpu/viruses/files.txt",
                 str(cpu) + "/", str(gpu) + "/"])
            for name in ("manifest.tsv", "files.txt", "SHA256SUMS", "READY"):
                self.assertTrue((gpu / "transfer/to_gpu/viruses" / name).is_file())
            self.assertEqual((gpu / sample_relative).read_bytes(),
                             samples.read_bytes())
            listed = (gpu / "transfer/to_gpu/viruses/files.txt").read_text().splitlines()
            self.assertEqual(set(listed), set(payload) | {sample_relative} | {
                f"transfer/to_gpu/viruses/{name}"
                for name in ("manifest.tsv", "files.txt", "SHA256SUMS", "READY")
            })
            if not external_samples:
                self.assertFalse((cpu / "transfer/metadata/samples.tsv").exists())
            run(["sha256sum", "--check", "transfer/to_gpu/viruses/SHA256SUMS"],
                cwd=gpu)
            output = run([
                "snakemake", "-n", "gpu_analysis_viruses", "--config",
                f"results_dir={gpu}",
                f"samples_file={gpu / sample_relative}",
                f"binning_file={gpu}/transfer/metadata/binning_groups.tsv",
            ])
            jobs = set(re.findall(r"^([a-z_]+)\s+1\s*$", output, re.MULTILINE))
            self.assertEqual(jobs, {"phastyle", "phastyle_install", "empathi",
                                    "empathi_install", "gpu_analysis_viruses"})


if __name__ == "__main__":
    unittest.main()
