# BIOVIR Champery 2023

This Snakemake workflow studies viral succession in river biofilms. It assembles metagenomes, detects and dereplicates viral contigs, reconstructs microbial MAGs, calculates viral and MAG abundance, predicts viral hosts and lifestyles, and annotates viral and microbial functions.

Most of the workflow runs on the CPU cluster. COMEBin, MetaCAT clustering, PhaStyle, and EMPathi run on the GPU cluster. Checked transfer manifests connect the two parts while allowing each cluster to use a different `/scratch` path.

## Configuration

Edit `config/config.yaml` before running. Set the sample and binning tables, `results_dir`, `databases_dir`, thread counts, and quality thresholds. Run Snakemake from `workflow/`; environments are defined under `envs/`.

For local execution:
```bash
cd workflow
snakemake TARGET --use-conda --cores 30
```

For Slurm, adapt account-specific options if necessary:

```bash
cd workflow
snakemake TARGET --use-conda --jobs 100 \
  --cluster-config ../config/slurm.yaml \
  --cluster "sbatch -N {cluster.nodes} -n {cluster.n} -c {threads} \
    -t {cluster.time} --qos={cluster.qos} {cluster.extra}"
```

Main targets are:
- `assembly_all`: preprocess and assemble all samples
- `prepare_gpu_transfer`: verify everything needed on the GPU cluster
- `gpu_analysis`: run COMEBin, MetaCAT, PhaStyle, and EMPathi
- `prepare_cpu_return`: verify GPU outputs before returning them
- `build_mag_dataset`: obtain MAG dataset with taxonomy, quality, and statistics
- `build_viral_dataset`: produce viral dataset with taxonomy, quality, and statistics
- `launch_quest`: produce the principal abundance outputs
- `analysis`: collect final analysis products

## CPU to GPU

On the CPU cluster, set `results_dir` to its scratch directory and run:

```bash
cd workflow
snakemake prepare_gpu_transfer --use-conda --jobs 100 \
  --cluster-config ../config/slurm.yaml \
  --cluster "sbatch -N {cluster.nodes} -n {cluster.n} -c {threads} \
    -t {cluster.time} --qos={cluster.qos} {cluster.extra}"
```

This creates `transfer/to_gpu/manifest.tsv`, `files.txt`, `SHA256SUMS`, and
`READY` below `results_dir`. `READY` appears only after every required file
exists, is non-empty, and has a checksum.

Copy the listed files and metadata while preserving relative paths:

```bash
cd CPU_RESULTS_DIR
rsync -av --files-from=transfer/to_gpu/files.txt ./ USER@GPU:GPU_RESULTS_DIR/
rsync -av transfer/to_gpu/ USER@GPU:GPU_RESULTS_DIR/transfer/to_gpu/
```

Keep the same repository revision on the GPU cluster, change `results_dir` to
`GPU_RESULTS_DIR`, and verify the copy:

```bash
cd GPU_RESULTS_DIR
sha256sum --check transfer/to_gpu/SHA256SUMS
```

Run all GPU work from the GPU repository checkout:

```bash
cd workflow
snakemake gpu_analysis --use-conda --jobs 20 \
  --cluster-config ../config/slurm.yaml \
  --cluster "sbatch -N {cluster.nodes} -n {cluster.n} -c {threads} \
    -t {cluster.time} --qos={cluster.qos} {cluster.extra}"
```

The Slurm configuration requests one L40S GPU for COMEBin, MetaCAT clustering,
PhaStyle, and EMPathi.

## GPU back to CPU

Build the return manifest on the GPU cluster:

```bash
cd workflow
snakemake prepare_cpu_return --use-conda --cores 1
```

Copy the final COMEBin bins, MetaCAT bins, PhaStyle predictions, and EMPathi
predictions back:

```bash
cd GPU_RESULTS_DIR
rsync -av --files-from=transfer/to_cpu/files.txt ./ USER@CPU:CPU_RESULTS_DIR/
rsync -av transfer/to_cpu/ USER@CPU:CPU_RESULTS_DIR/transfer/to_cpu/
```

Verify on the CPU cluster:

```bash
cd CPU_RESULTS_DIR
sha256sum --check transfer/to_cpu/SHA256SUMS
```

Restore the CPU cluster's `results_dir` and resume downstream processing, for
example:

```bash
cd workflow
snakemake metawrap_all --use-conda --jobs 100 \
  --cluster-config ../config/slurm.yaml \
  --cluster "sbatch -N {cluster.nodes} -n {cluster.n} -c {threads} \
    -t {cluster.time} --qos={cluster.qos} {cluster.extra}"
```
