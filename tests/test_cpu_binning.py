"""Check that CPU binning connects directly to assemblies and selected BAMs."""

import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]


@unittest.skipUnless(shutil.which("snakemake"), "requires Snakemake")
class CpuBinningTests(unittest.TestCase):
    def test_binners_from_local_assembly_and_bam(self):
        with tempfile.TemporaryDirectory() as directory:
            tmp = Path(directory)
            for folder in ("workflow", "config", "envs"):
                shutil.copytree(ROOT / folder, tmp / folder,
                                ignore=shutil.ignore_patterns(
                                    "__pycache__", ".snakemake", "slurm-*.out"))
            results = tmp / "results"
            samples = tmp / "samples.tsv"
            groups = tmp / "groups.tsv"
            samples.write_text("SampleA\t/no/raw/reads/SampleA_R1.fastq.gz\n")
            groups.write_text("Sample name\tSamples to bin\nSampleA\tSampleA\n")
            for name in (
                "megahit/SampleA_megahit/SampleA.filtered.renamed.contigs.fa",
                "bins/minimap2/pairs_merged/SampleA_vs_SampleA_sorted_mapping.bam",
                "bins/minimap2/pairs_merged/SampleA_vs_SampleA_sorted_mapping.bam.bai",
            ):
                path = results / name
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_text("fixture\n")
            targets = [str(results / path) for path in (
                "bins/SampleA/comebin/comebin_res/comebin_res_bins",
                "bins/SampleA/metacat/bins",
            )]
            run = subprocess.run(
                ["snakemake", "-n", "-p", "--cores", "16", *targets,
                 "--config", f"results_dir={results}",
                 f"samples_file={samples}", f"binning_file={groups}"],
                cwd=tmp / "workflow", text=True, stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                env=dict(os.environ, XDG_CACHE_HOME=str(tmp / "cache")),
            )
            self.assertEqual(run.returncode, 0, run.stdout)
            for rule in ("prepare_comebin_bams", "comebin", "metacat_cov",
                         "metacat_seed", "metacat_cluster"):
                self.assertRegex(run.stdout, rf"(?m)^{rule}\s+1\s*$")
            self.assertIn("run_comebin.sh -d cpu", run.stdout)
            self.assertIn(f"-p {results}/bins/SampleA/comebin_bams", run.stdout)
            self.assertIn("--swdpgmm-engine cpu", run.stdout)
            self.assertNotIn("comebin_preprocess", run.stdout)
            self.assertNotIn("data_augmentation", run.stdout)
            self.assertNotRegex(run.stdout, r"(?m)^mapping_minimap2_for_binning\s+1\s*$")


if __name__ == "__main__":
    unittest.main()
