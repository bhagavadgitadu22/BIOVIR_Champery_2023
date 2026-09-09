# GPU and CPU workflow transfers

Most rules run on the CPU cluster. COMEBin, MetaCAT clustering, PhaStyle, and
EmPATHi run on the GPU cluster. Both checkouts should use the same repository
revision, but each may configure a different `results_dir`.

The transfer and execution targets are split into `mags` and `viruses`. The
unsuffixed targets remain convenient aggregates that run both branches.

The viral branch does not read MAG binning groups. If MAG bins already exist
and only viral GPU work is needed, use the `_viruses` targets below; old or
missing entries in `binning_file` will not prevent the workflow from loading.
The binning groups are validated only when a rule that generates MAG bins or
`prepare_gpu_transfer_mags` is requested. The unsuffixed aggregate targets
include the MAG branch and therefore still require valid binning groups.

## CPU to GPU

On the CPU cluster, choose the branch needed. For MAG binning:

```bash
cd workflow
snakemake prepare_gpu_transfer_mags --use-conda --jobs 100 \
  --cluster-config ../config/slurm.yaml \
  --cluster "sbatch -N {cluster.nodes} -n {cluster.n} -c {threads} \
    -t {cluster.time} --qos={cluster.qos} {cluster.extra}"
```

For viral GPU analyses only:

```bash
snakemake prepare_gpu_transfer_viruses --use-conda --jobs 100 \
  --cluster-config ../config/slurm.yaml \
  --cluster "sbatch -N {cluster.nodes} -n {cluster.n} -c {threads} \
    -t {cluster.time} --qos={cluster.qos} {cluster.extra}"
```

Use `prepare_gpu_transfer` to prepare both. Each branch creates `manifest.tsv`,
`files.txt`, `SHA256SUMS`, and `READY` below `transfer/to_gpu/mags/` or
`transfer/to_gpu/viruses/`. `READY` is written only after every required file
exists, is non-empty, and has a checksum.

Copy the listed files while preserving paths relative to `results_dir`:

```bash
cd CPU_RESULTS_DIR
BRANCH=viruses  # or mags
rsync -av --files-from="transfer/to_gpu/$BRANCH/files.txt" ./ USER@GPU:GPU_RESULTS_DIR/
rsync -av "transfer/to_gpu/$BRANCH/" \
  "USER@GPU:GPU_RESULTS_DIR/transfer/to_gpu/$BRANCH/"
```

On the GPU cluster, verify before starting jobs:

```bash
cd GPU_RESULTS_DIR
BRANCH=viruses  # or mags
sha256sum --check "transfer/to_gpu/$BRANCH/SHA256SUMS"
```

Set `results_dir` to `GPU_RESULTS_DIR`, then run:

```bash
cd workflow
snakemake gpu_analysis_viruses --use-conda --jobs 20 \
  --cluster-config ../config/slurm.yaml \
  --cluster "sbatch -N {cluster.nodes} -n {cluster.n} -c {threads} \
    -t {cluster.time} --qos={cluster.qos} {cluster.extra}"
```

Use `gpu_analysis_mags` for COMEBin and MetaCAT, or `gpu_analysis` for both
branches.

## GPU back to CPU

On the GPU cluster, build the checked return manifest for the completed branch:

```bash
cd workflow
snakemake prepare_cpu_return_viruses --use-conda --cores 1
```

Use `prepare_cpu_return_mags` for COMEBin and MetaCAT, or
`prepare_cpu_return` for both branches. Copy only the selected branch back to
the CPU results directory:

```bash
cd GPU_RESULTS_DIR
BRANCH=viruses  # or mags
rsync -av --files-from="transfer/to_cpu/$BRANCH/files.txt" ./ USER@CPU:CPU_RESULTS_DIR/
rsync -av "transfer/to_cpu/$BRANCH/" \
  "USER@CPU:CPU_RESULTS_DIR/transfer/to_cpu/$BRANCH/"
```

Verify the returned files on the CPU cluster:

```bash
cd CPU_RESULTS_DIR
BRANCH=viruses  # or mags
sha256sum --check "transfer/to_cpu/$BRANCH/SHA256SUMS"
```

Restore the CPU checkout's `results_dir` setting and resume the desired target.
Always inspect a dry run before submitting the resumed workflow:

```bash
cd workflow
snakemake -n metawrap_all
```
