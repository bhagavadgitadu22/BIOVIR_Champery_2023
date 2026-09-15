# GPU and CPU workflow transfers

Most rules run on the CPU cluster. COMEBin, MetaCAT clustering, PhaStyle, and
EmPATHi run on the GPU cluster. Specific rules allow transferring the required files to the GPU cluster, running the GPU analyses, and returning the results to the CPU cluster. The transfer rules are split into two branches: MAG binning and viral analyses.

## CPU to GPU

On the CPU cluster, choose the branch needed (viruses or mags). To produce all the files necessary to run the viral GPU analyses, run:

```bash
cd workflow
SMK_CLUSTER="sbatch -q {cluster.qos} -N {cluster.nodes} -n {cluster.n} -c {threads} -t {cluster.time}"
sbatch -q serial -N 1 -n 1 -c 1 -t 60:00:00 --wrap="snakemake -j 100 --use-conda --conda-frontend conda --keep-going --cluster-config \"../config/slurm.yaml\" --cluster \"${SMK_CLUSTER}\" -p prepare_gpu_transfer_viruses"
```

Use `prepare_gpu_transfer_mags` to prepare the MAG branch and `prepare_gpu_transfer` to prepare both viruses and mags transfer. 
Each branch creates `manifest.tsv`, `files.txt`, `SHA256SUMS`, and `READY` below `transfer/to_gpu/viruses/` or `transfer/to_gpu/mags/`. `READY` is written only after every required file exists, is non-empty, and has a checksum.

Copy the files listed in `files.txt` while preserving paths relative to `results_dir` with:

```bash
BRANCH=viruses # or mags
CPU_RESULTS_DIR=/scratch/boutroux/METALP
GPU_RESULTS_DIR=/scratch/boutroux/METALP
rsync -av --files-from="$CPU_RESULTS_DIR/transfer/to_gpu/$BRANCH/files.txt" "$CPU_RESULTS_DIR/" boutroux@lyra.hpc.epfl.ch:"$GPU_RESULTS_DIR/"
```

**Warning:** The destination results root must exist beforehand.

Connect to your GPU cluster and verify before starting jobs that the SHA sum is correct (ie all files were copied correctly):

```bash
cd GPU_RESULTS_DIR
BRANCH=viruses # or mags
sha256sum --check "transfer/to_gpu/$BRANCH/SHA256SUMS"
```

In the GPU checkout's `config/config.yaml`, set these paths to the actual GPU
results root (for me no need as CPU_RESULTS_DIR and GPU_RESULTS_DIR are the same).

You can then run the GPU analyses with:

```bash
cd workflow
sbatch -p rtx6000 -t 60:00:00 --wrap="snakemake -j 100 --use-conda --conda-frontend conda --keep-going --cluster-config \"../config/slurm.yaml\" --cluster \"${SMK_CLUSTER}\" -p gpu_analysis_viruses"
```

Use `gpu_analysis_mags` for MAG rules, or `gpu_analysis` for both branches.

## GPU back to CPU

Once your rules have been completed on the GPU cluster, you can transfer the results back to the CPU cluster. On the GPU cluster, build the checked return manifest for the completed branch:

```bash
snakemake -j 100 --use-conda --conda-frontend conda --keep-going -p prepare_cpu_return_viruses
```

Use `prepare_cpu_return_mags` for COMEBin and MetaCAT, or `prepare_cpu_return` for both branches. 
Copy the files back to the CPU cluster:

```bash
cd GPU_RESULTS_DIR
BRANCH=viruses # or mags
rsync -av --files-from="transfer/to_cpu/$BRANCH/files.txt" "$GPU_RESULTS_DIR/" boutroux@jed.epfl.ch:"$CPU_RESULTS_DIR/"
```

Verify the returned files on the CPU cluster:

```bash
cd CPU_RESULTS_DIR
BRANCH=viruses # or mags
sha256sum --check "transfer/to_cpu/$BRANCH/SHA256SUMS"
```

Update the CPU checkout's `config/config.yaml` to point to the CPU results root if necessary (for me no need as CPU_RESULTS_DIR and GPU_RESULTS_DIR are the same).
You can then resume the desired target, for example `viral_normalised_abundances`.
