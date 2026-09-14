# GPU and CPU workflow transfers

Most rules run on the CPU cluster. COMEBin, MetaCAT clustering, PhaStyle, and
EmPATHi run on the GPU cluster. Both checkouts should use the same repository
revision, but each may configure a different `results_dir`.

The transfer and execution targets are split into `mags` and `viruses`. The
unsuffixed targets remain convenient aggregates that run both branches.

The viral branch does not read MAG binning groups. If MAG bins already exist
and only viral GPU work is needed, use the `_viruses` targets below; old or
missing entries or a missing `binning_file` will not prevent the workflow from loading.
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

The transfer includes the existing `samples_file` at its path relative to
`results_dir` (for example, `samples.tsv`). Only a sample table outside
`results_dir` is copied to `transfer/metadata/samples.tsv` for transfer.
The MAG branch also stages `binning_file` as `transfer/metadata/binning_groups.tsv`;
the viral branch does not read or transfer a binning table.
The sample table is needed to load the workflow; the raw reads listed in it
are not needed for GPU analysis. The viral payload contains the dereplicated
circular viral FASTA used by PhaStyle and the Pharokka proteins used by EmPATHi.
Regenerate the transfer manifest if it was prepared with an older checkout.

Copy the listed files while preserving paths relative to `results_dir`:

```bash
BRANCH=viruses  # or mags
CPU_RESULTS_DIR=/scratch/boutroux/METALP
GPU_RESULTS_DIR=/scratch/boutroux/METALP
rsync -av --files-from="$CPU_RESULTS_DIR/transfer/to_gpu/$BRANCH/files.txt" \
  "$CPU_RESULTS_DIR/" boutroux@lyra.hpc.epfl.ch:/scratch/boutroux/METALP/
```

`files.txt` includes the four transfer control files, so this single command
creates their parent directories too. The destination results root must exist;
no separate copy or wildcard for the transfer directory is needed.

On the GPU cluster, verify before starting jobs:

```bash
cd GPU_RESULTS_DIR
BRANCH=viruses  # or mags
sha256sum --check "transfer/to_gpu/$BRANCH/SHA256SUMS"
```

In the GPU checkout's `config/config.yaml`, set these paths to the actual GPU
results root (replace `/scratch/boutroux/METALP` if needed):

```yaml
results_dir: /scratch/boutroux/METALP
samples_file: /scratch/boutroux/METALP/samples.tsv
```

Use the sample table's relative path from `files.txt`: preserve its original
location within the results root, or use `transfer/metadata/samples.tsv` if
the CPU table was external. For MAG analysis, also set `binning_file` to
`/scratch/boutroux/METALP/transfer/metadata/binning_groups.tsv`. Viral analysis
does not require changing `binning_file` or having that file on the GPU cluster.

Keep the read paths in the sample table unchanged. Check a dry run first,
then submit:

```bash
cd workflow
snakemake -n gpu_analysis_viruses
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
```

Verify the returned files on the CPU cluster:

```bash
cd CPU_RESULTS_DIR
BRANCH=viruses  # or mags
sha256sum --check "transfer/to_cpu/$BRANCH/SHA256SUMS"
```

Use the CPU checkout's original `results_dir`, `samples_file`, and `binning_file`
settings and resume the desired target.
Always inspect a dry run before submitting the resumed workflow:

```bash
cd workflow
snakemake -n metawrap_all
```
