# BIOVIR Champery 2023

This Snakemake workflow studies viral succession in river biofilms. It assembles metagenomes, detects and dereplicates viral contigs, reconstructs microbial MAGs, calculates viral and MAG abundance, predicts viral hosts and lifestyles, and annotates viral and microbial functions.

This workflow runs on a Slurm cluster. MAG binning with MetaBAT2, COMEBin, and MetaCAT runs on CPU. COMEBin performs feature extraction and clustering in a single rule. PhaStyle and EMPathi retain their GPU job settings.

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

## Documentation

- [Archiving results and restarting from `/scratch`](docs/SAVE_AND_RESTART.md)
- [Workflow methods and biological choices](docs/METHODS.md)

### Raw-bin domain report

From `workflow/`, run `snakemake --use-conda --cores 16 bin_domain_report`
(or use the existing cluster invocation with `bin_domain_report` as the target).
The target builds missing raw MetaBAT2, COMEBin and MetaCAT bins and
DeepMicroClass predictions for `SAMPLES_MAG` (excluding controls). It does not
require MetaWRAP, genome QC, taxonomy or dereplication. All three binners run on CPU.

The combined output is `<results_dir>/bins/qc/bin_domain_report.tsv`; per-assembly
reports are `<results_dir>/bins/<assembly>/bin_domain_report.tsv`.
Each row identifies the assembly, binner, original bin, source FASTA, contig count
and total length. Only `.fa`, `.fna` and `.fasta` files in each
raw-bin directory are read. Empty bin directories contribute no rows.

For each of the five DeepMicroClass classes, the report gives:

- `Hard_fraction_*`: bases in contigs whose unique maximum score selects that
  class, divided by total bin bases.
- `Proportional_fraction_*`: sum of contig length times its class score divided
  by its score sum, divided by total bin bases. These are normalized score
  weights, **not calibrated probabilities**. Negative/nonfinite scores cause an
  error rather than an implicit change of normalization.

Missing predictions and all-zero scores are Unclassified in both methods.
Tied positive maxima are Unclassified for hard assignment but distributed
proportionally for score weighting. Unclassified fractions are omitted from the
output. For either method, the Unclassified fraction is one minus the sum of its
five reported fractions, subject to rounding. Metadata columns are `Assembly`, `Source_binner`, `Original_bin_ID`,
`Source_FASTA`, `Contig_count`, and `Total_length` (bases), in that order.

The report also reads each assembly's full GFA graph and adds three
length-weighted columns. For bin B, choose connected component C maximizing
the summed length of bin contigs in C:

- `GFA_dominant_component`: component ID (lexically smallest segment ID).
- `GFA_max_component_bin_fraction`: bp in B intersect C / total bin bp.
- `GFA_dominant_component_purity`: bp in B intersect C / total component bp.

Components use undirected GFA links, including isolated segments and short
segments excluded from binning. Lengths are summed segment lengths without
subtracting graph overlaps. Ties in bin bp select the lexical component ID.
Assembly prefixes are removed from bin contig IDs for graph lookup. Missing
segments or bin/GFA length mismatches cause an error rather than misleading
fractions. Graph connectivity is assembly evidence, not proof of one genome.

`Candidate_group` is Prokaryotic when the sum of hard Prokaryote and Plasmid
fractions is strictly greater than 0.5,
Eukaryotic when the hard Eukaryote fraction is strictly greater than 0.5,
EukaryoteVirus when the hard EukaryoteVirus fraction is strictly greater than 0.5,
and ProkaryoteVirus when the hard ProkaryoteVirus fraction is strictly greater
than 0.5. Otherwise (including exactly 0.5), it is Undetermined. This is an inspection label, not a quality assessment.
Plasmid remains a separate class in both sets of score columns. No candidate
directories are created and no bins are removed, split or routed by this target.
