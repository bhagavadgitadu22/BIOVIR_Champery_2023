# Archive results and restart later

The `create_output_manifest` rule inventories only the explicitly declared
final scientific products: representative MAG and viral FASTAs, MAG QC and
viral clustering/correction reports, assembly/MAG/viral/USCG statistics,
normalized abundances, and the outputs collected by the `analysis` rule. It
does not archive software installations, databases, logs, BAMs, or other
intermediates. Paths are relative to `results_dir`, so the same
scientific-results structure can be archived under `/work` and restored under
`/scratch`.

## Create or refresh the manifest

The scientific products are explicit Snakemake inputs, so the manifest is
rebuilt when one of them changes. Use `--forcerun` only when you want to refresh
checksums despite unchanged inputs:

```bash
cd workflow
snakemake create_output_manifest --forcerun create_output_manifest \
  --use-conda --jobs 100 \
  --cluster-config ../config/slurm.yaml \
  --cluster "sbatch -N {cluster.nodes} -n {cluster.n} -c {threads} \
    -t {cluster.time} --qos={cluster.qos} {cluster.extra}"
```

The rule writes `manifest.tsv`, `files.txt`, `SHA256SUMS`, and `READY` under
`results_dir/transfer/scientific_results/`. `READY` is written last.

## Copy from `/scratch` to `/work`

Use explicit paths and verify the archive before deleting anything from
`/scratch`:

```bash
SCRATCH_RESULTS=/scratch/boutroux/BioVir
WORK_ARCHIVE=/work/river/BioVir/BIOVIR_Champery_2023_results
mkdir -p "$WORK_ARCHIVE"
cd "$SCRATCH_RESULTS"
rsync -av --files-from=transfer/scientific_results/files.txt ./ "$WORK_ARCHIVE"/
rsync -av transfer/scientific_results/ "$WORK_ARCHIVE"/transfer/scientific_results/
cd "$WORK_ARCHIVE"
sha256sum --check transfer/scientific_results/SHA256SUMS
```

Do not remove the scratch copy unless every checksum reports `OK`.

## Restore from `/work` to `/scratch`

```bash
WORK_ARCHIVE=/work/river/BioVir/BIOVIR_Champery_2023_results
SCRATCH_RESULTS=/scratch/boutroux/BioVir
mkdir -p "$SCRATCH_RESULTS"
cd "$WORK_ARCHIVE"
rsync -av --files-from=transfer/scientific_results/files.txt ./ "$SCRATCH_RESULTS"/
rsync -av transfer/scientific_results/ "$SCRATCH_RESULTS"/transfer/scientific_results/
cd "$SCRATCH_RESULTS"
sha256sum --check transfer/scientific_results/SHA256SUMS
```

Use the same workflow revision that created the archive and set `results_dir`
in `config/config.yaml` to `SCRATCH_RESULTS`.

## Add a rule and restart from the previous endpoint

After restoring, add the downstream rule to the workflow and make its inputs
refer to existing declared outputs. Check the proposed DAG before submitting:

```bash
cd /path/to/BIOVIR_Champery_2023/workflow
snakemake -n NEW_RULE
snakemake NEW_RULE --use-conda --jobs 100 \
  --cluster-config ../config/slurm.yaml \
  --cluster "sbatch -N {cluster.nodes} -n {cluster.n} -c {threads} \
    -t {cluster.time} --qos={cluster.qos} {cluster.extra}"
```

Make a new downstream rule consume the restored scientific files directly. In
that case, their missing upstream intermediates do not need to be restored.

Empty sentinel outputs whose only purpose was to record completion (for example
an installation or transfer `READY` marker) may be recreated with `touch` if the
state they certify has independently been restored or regenerated. Do not touch
missing FASTA, annotation, database, table, or BAM outputs: that would tell
Snakemake that biologically required data exist when they do not. If an existing
rule, environment, parameter, or input definition changed, Snakemake may
correctly schedule upstream work again; review the dry run before creating any
sentinel marker.
