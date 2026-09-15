# BIOVIR Champery 2023

This Snakemake workflow studies viral succession in river biofilms. It assembles metagenomes, detects and dereplicates viral contigs, reconstructs microbial MAGs, calculates viral and MAG abundance, predicts viral hosts and lifestyles, and annotates viral and microbial functions.

This workflow was ran on on a slurm cluster with two parts: a CPU cluster and a GPU cluster. Most of the workflow runs on the CPU cluster, while COMEBin, MetaCAT clustering, PhaStyle, and EMPathi run on the GPU cluster. Checked transfer manifests connect the two parts while allowing each cluster to use a different `/scratch` path.

## Configuration

First download the repository:
```bash
git clone https://github.com/bhagavadgitadu22/BIOVIR_Champery_2023
cd BIOVIR_Champery_2023
```

Edit `config/config.yaml` before running. Set the paths to the sample and binning tables, `results_dir`, `databases_dir`. You can update thread counts, and quality thresholds. You can set other slurm-specific options in `config/slurm.yaml`.

Move to `workflow/` to run Snakemake. To start slurm jobs on our setup, we do:
```bash
cd workflow
SMK_CLUSTER="sbatch -q {cluster.qos} -N {cluster.nodes} -n {cluster.n} -c {threads} -t {cluster.time} {cluster.extra}"
sbatch -q serial -N 1 -n 1 -c 1 -t 24:00:00 --wrap="snakemake -j 100 --use-conda --conda-frontend conda --keep-going --cluster-config \"../config/slurm.yaml\" --cluster \"${SMK_CLUSTER}\" -p RULE_TARGET"
```

Main targets are:
- `build_assemblies`: preprocess and assemble all samples
- `build_mag_dataset`: obtain MAG dataset with taxonomy, quality, and statistics
- `build_viral_dataset`: produce viral dataset with taxonomy, quality, and statistics
- `build_normalised_abundances`: produce the principal abundance outputs
- `build_mapping_patterns`: produce the principal viral mapping pattern outputs
- `all_analysis`: collect final analysis products
- `create_output_manifest`: inventory final scientific results for backup or restoration

To switch between the CPU and GPU clusters, you have specific targets:
- `prepare_gpu_transfer_mags` / `prepare_gpu_transfer_viruses`: verify one GPU branch; `prepare_gpu_transfer` does both
- `gpu_analysis_mags` / `gpu_analysis_viruses`: run one GPU branch; `gpu_analysis` does both
- `prepare_cpu_return_mags` / `prepare_cpu_return_viruses`: verify one return branch; `prepare_cpu_return` does both

## Documentation

- [GPU and CPU workflow transfers](docs/GPU_CPU_TRANSFERS.md)
- [Archiving results and restarting from `/scratch`](docs/SAVE_AND_RESTART.md)
- [Workflow methods and biological choices](docs/METHODS.md)

### Raw-bin domain report

From `workflow/`, run `snakemake --use-conda --cores 16 bin_domain_report`
(or use the existing cluster invocation with `bin_domain_report` as the target).
The target builds missing raw MetaBAT2, COMEBin and MetaCAT bins and
DeepMicroClass predictions for `SAMPLES_MAG` (excluding controls). It does not
require MetaWRAP, genome QC, taxonomy or dereplication. Existing GPU requirements
for the binners still apply.

The combined output is `<results_dir>/bins/qc/bin_domain_report.tsv`; per-assembly
reports are `<results_dir>/bins/<assembly>/bin_domain_report.tsv`.
Each row identifies the assembly, binner, original bin, unique bin ID, source
FASTA, total length and contig count. Only `.fa`, `.fna` and `.fasta` files in each
raw-bin directory are read. Empty bin directories contribute no rows.

For each of the five DeepMicroClass classes plus Unclassified, the report gives:

- `Hard_fraction_*`: bases in contigs whose unique maximum score selects that
  class, divided by total bin bases.
- `Proportional_fraction_*`: sum of contig length times its class score divided
  by its score sum, divided by total bin bases. These are normalized score
  weights, **not calibrated probabilities**. Negative/nonfinite scores cause an
  error rather than an implicit change of normalization.

Missing predictions and all-zero scores are Unclassified in both methods.
Tied positive maxima are Unclassified for hard assignment but distributed
proportionally for score weighting. Missing-prediction contig/base counts are
also reported. Each method's six fractions sums to one, subject to rounding.

`Prokaryotic_routing_fraction` is the sum of hard Prokaryote and Plasmid fractions.
`Candidate_group` is Prokaryotic when that sum is strictly greater than 0.5,
Eukaryotic when the hard Eukaryote fraction is strictly greater than 0.5, and
Undetermined otherwise. This is an inspection label, not a quality assessment.
Plasmid remains a separate class in both sets of score columns. No candidate
directories are created and no bins are removed, split or routed by this target.
