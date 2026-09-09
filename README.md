# BIOVIR Champery 2023

This Snakemake workflow studies viral succession in river biofilms. It assembles metagenomes, detects and dereplicates viral contigs, reconstructs microbial MAGs, calculates viral and MAG abundance, predicts viral hosts and lifestyles, and annotates viral and microbial functions.

Most of the workflow runs on the CPU cluster. COMEBin, MetaCAT clustering, PhaStyle, and EMPathi run on the GPU cluster. Checked transfer manifests connect the two parts while allowing each cluster to use a different `/scratch` path.

## Configuration

First download the repository:
```bash
git clone https://github.com/bhagavadgitadu22/BIOVIR_Champery_2023
cd BIOVIR_Champery_2023
```

Edit `config/config.yaml` before running. Set the sample and binning tables, `results_dir`, `databases_dir`, thread counts, and quality thresholds. For Slurm, adapt account-specific options if necessary.

Move to `workflow/` to run Snakemake. To start slurm jobs on our setup, we do:
```bash
cd workflow
SMK_CLUSTER="sbatch -q {cluster.qos} -N {cluster.nodes} -n {cluster.n} -c {threads} -t {cluster.time}"
snakemake TARGET --use-conda --jobs 100 \
  --cluster-config ../config/slurm.yaml \
  --cluster "sbatch -N {cluster.nodes} -n {cluster.n} -c {threads} \
    -t {cluster.time} --qos={cluster.qos} {cluster.extra}"
```

Main targets are:

- `assembly_all`: preprocess and assemble all samples
- `prepare_gpu_transfer_mags` / `prepare_gpu_transfer_viruses`: verify one GPU branch; `prepare_gpu_transfer` does both
- `gpu_analysis_mags` / `gpu_analysis_viruses`: run one GPU branch; `gpu_analysis` does both
- `prepare_cpu_return_mags` / `prepare_cpu_return_viruses`: verify one return branch; `prepare_cpu_return` does both
- `build_mag_dataset`: obtain MAG dataset with taxonomy, quality, and statistics
- `build_viral_dataset`: produce viral dataset with taxonomy, quality, and statistics
- `build_normalised_abundances`: produce the principal abundance outputs
- `analysis`: collect final analysis products
- `create_output_manifest`: inventory final scientific results for backup or restoration

## Documentation

- [GPU and CPU workflow transfers](docs/GPU_CPU_TRANSFERS.md)
- [Archiving results and restarting from `/scratch`](docs/SAVE_AND_RESTART.md)
- [Workflow methods and biological choices](docs/METHODS.md)
