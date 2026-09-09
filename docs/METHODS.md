# Workflow methods and non-obvious biological choices

This is a compact methods record for choices hidden in rules, configuration, or
helper scripts. Sections follow the numbered Snakemake rule directories. Values
below are the effective workflow values; update this file when they change.

## Key resources table

The tables follow the Cell Press STAR Methods convention. Software identifiers
are the versions, revisions, or image tags used by this workflow.

### Software and algorithms

| REAGENT or RESOURCE | SOURCE | IDENTIFIER |
| --- | --- | --- |
| Snakemake | [Mölder et al.; Snakemake](https://snakemake.github.io/) | v7.32.4 |
| Mamba | [mamba-org](https://mamba.readthedocs.io/) | v1.5.6 |
| Python | [Python Software Foundation](https://www.python.org/) | v3.10.13; task-specific environments use v3.11.5 or v3.12.1 |
| FastQC | [Babraham Bioinformatics](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/) | v0.12.1 |
| cutadapt | [Martin; cutadapt](https://cutadapt.readthedocs.io/) | v4.6 |
| MultiQC | [Ewels et al.; MultiQC](https://multiqc.info/) | v1.19 |
| MEGAHIT | [Li et al.; MEGAHIT](https://github.com/voutcn/megahit) | v1.2.9 |
| GFA1 | [GFA1 utilities](https://github.com/lh3/gfa1) | v0.53 |
| MetaBAT2 | [Kang et al.; MetaBAT2](https://bitbucket.org/berkeleylab/metabat/) | v2.15 |
| COMEBin | [Wang et al.; COMEBin](https://github.com/ziyewang/COMEBin) | v1.1.0 |
| PyTorch; CUDA runtime for COMEBin | [PyTorch](https://pytorch.org/) | v2.13.0; v11.8 |
| MetaCAT | [Liu et al.; MetaCAT](https://github.com/liu-congcong/MetaCAT) | v1.0.6 |
| CuPy CUDA 12.x for MetaCAT | [CuPy](https://pypi.org/project/cupy-cuda12x/) | v13.3.0 |
| MetaWRAP CheckM2 fork | [masalgar/metaWRAP](https://github.com/masalgar/metaWRAP) | commit `fc04201` |
| MetaWRAP | [Uritskiy et al.; MetaWRAP](https://github.com/bxlab/metaWRAP) | v1.3.2 |
| CheckM2 | [Chklovski et al.; CheckM2](https://github.com/chklovski/CheckM2) | v1.0.1 |
| GUNC | [Orakov et al.; GUNC](https://github.com/grp-bork/gunc) | v1.1.0 |
| dRep | [Olm et al.; dRep](https://github.com/MrOlm/drep) | v3.6.2 |
| GTDB-Tk | [Chaumeil et al.; GTDB-Tk](https://github.com/Ecogenomics/GTDBTk) | v2.7.2 |
| geNomad | [Camargo et al.; geNomad](https://github.com/apcamargo/genomad) | v1.12.0 |
| CheckV | [Nayfach et al.; CheckV](https://bitbucket.org/berkeleylab/checkv/) | v1.1.1 |
| BLAST+ | [NCBI](https://blast.ncbi.nlm.nih.gov/doc/blast-help/downloadblastdata.html) | v2.15.0 |
| Biopython | [Cock et al.; Biopython](https://biopython.org/) | v1.81 |
| SeqKit | [Shen et al.; SeqKit](https://bioinf.shenwei.me/seqkit/) | v2.6.1; USCG environment v0.8.1 |
| SeqTK | [Li; SeqTK](https://github.com/lh3/seqtk) | v1.4; USCG environment v1.5 |
| Bakta | [Schwengers et al.; Bakta](https://github.com/oschwengers/bakta) | v1.9.4 |
| Pharokka | [Bouras et al.; Pharokka](https://github.com/gbouras13/pharokka) | v1.10.1 |
| CheckAMG | [CheckAMG](https://github.com/Rounge-lab/CheckAMG) | v1.1.1 |
| DefenseFinder | [Tesson et al.; DefenseFinder](https://github.com/mdmparis/defense-finder) | v3.0.0 |
| EmPATHi | [Boulay et al.; EmPATHi](https://huggingface.co/AlexandreBoulay/EmPATHi) | commit `7e9cccc00b29e11db1c0bfa066167e8026ef981c` |
| PhaStyle | [PhaStyle](https://github.com/nbrg-ppcu/PhaStyle) | container `obalasz/phastyle:v1.1` |
| iPHoP | [Roux et al.; iPHoP](https://github.com/simroux/iphop) | v1.4.2 |
| gRodon | [Weissman et al.; gRodon](https://github.com/jlw-ecoevo/gRodon2) | v2.7.2; R v4.3.3 |
| minimap2 | [Li; minimap2](https://github.com/lh3/minimap2) | v2.31 |
| SAMtools | [Danecek et al.; SAMtools](https://www.htslib.org/) | v1.24 |
| CoverM | [CoverM](https://github.com/wwood/CoverM) | v0.8.0 |
| BEDTools | [Quinlan and Hall; BEDTools](https://bedtools.readthedocs.io/) | v2.31.1 |
| theBIGbam | [theBIGbam](https://github.com/bede/thebigbam) | v0.7.0 |
| Pyrodigal | [Larralde; Pyrodigal](https://github.com/althonos/pyrodigal) | v3.6.3.post1 |
| HMMER | [Eddy; HMMER](http://hmmer.org/) | v3.4 |

Different rules use SeqKit/SeqTK from different environments. The assembly
filter uses SeqKit 2.6.1; the USCG environment uses SeqKit 0.8.1 and SeqTK 1.5;
viral extraction/dereplication uses SeqTK 1.4.

### Deposited data and reference databases

| REAGENT or RESOURCE | SOURCE | IDENTIFIER |
| --- | --- | --- |
| Sample and read metadata | This study | `data/samples.tsv` |
| Co-abundance binning groups | This study | `data/binning_groups.tsv` |
| Universal single-copy gene profiles | This workflow | `data/all_USCG.hmm` |
| GTDB | [Genome Taxonomy Database](https://gtdb.ecogenomic.org/) | release R232 |
| CheckV database | [CheckV](https://portal.nersc.gov/CheckV/) | v1.5 |
| Bakta database | [Bakta](https://github.com/oschwengers/bakta) | v6 |
| GUNC reference database | [GUNC](https://github.com/grp-bork/gunc) | ProGenomes 2.1 |
| iPHoP reference database | [iPHoP](https://bitbucket.org/srouxjgi/iphop/src/main/) | `Jun_2025_pub_rw` |
| CheckAMG database | [CheckAMG](https://github.com/Rounge-lab/CheckAMG) | `CheckAMG_db_v1_20260128` |
| CheckM2 database | [CheckM2](https://github.com/chklovski/CheckM2) | `uniref100.KO.1.dmnd`; release not encoded in path |
| geNomad database | [geNomad](https://github.com/apcamargo/genomad) | release not encoded in path |
| Pharokka database | [Pharokka](https://github.com/gbouras13/pharokka) | release not encoded in path |
| DefenseFinder models | [DefenseFinder](https://github.com/mdmparis/defense-finder) | updated at execution; mutable |

The geNomad, Pharokka, and CheckM2 paths do not currently encode a complete
database release.
DefenseFinder runs `defense-finder update`, so its model release is mutable and
must be captured from the run logs/provenance before publication. A versioned
software package does not by itself freeze its separately downloaded database.

## 1. Read preprocessing and assembly

- Cutadapt retains read pairs whose reads satisfy the 50 bp minimum length.
- MEGAHIT assemblies are converted through FASTG/GFA and filtered with SeqKit.
  Only contigs of at least 1,000 bp enter MAG reconstruction and viral detection.
- Sample names control routing. Names containing `Control` are excluded from MAG
  reconstruction and viral discovery but are retained for abundance mapping.
  Names containing `VG` use geNomad's `virome` composition; all others use
  `metagenome`. Sample naming is therefore part of the method.

## 2. MAG reconstruction and selection

### Co-abundance groups

Assemblies are made per sample, but the BAMs listed for each assembly in
`data/binning_groups.tsv` are jointly supplied to the binners. These manual
groups determine which samples contribute differential coverage; they do not
co-assemble their reads. Changing them can change recovered MAGs.

MetaBAT2, COMEBin, and MetaCAT bins are reconciled with a pinned CheckM2-enabled
MetaWRAP fork. MetaWRAP intentionally uses 0% minimum completeness and 100%
maximum contamination so unusual or poor bins reach the common QC stage.

### Retain all MAGs during dRep clustering

All recovered MAGs enter dRep, including CheckM2/GUNC failures. dRep uses
`-comp 0 -con 100`, 95% secondary ANI (`-sa 0.95`), and 30% minimum overlap
(`-nc 0.30`). Low overlap accommodates incomplete genomes, but clusters based on
a small shared fraction need more caution than near-complete comparisons.

This is intentional because recovery quality may vary systematically among
taxa. QC is metadata rather than an entry filter. `statistics_mag_dataset.tsv`
contains CheckM2 values, GTDB-Tk taxonomy, GUNC status, quality level, N50,
intactness, configured `Pass_QC`, dRep cluster, representative status, and
cluster size for every input MAG.

dRep representative scoring is completeness - 5 × contamination + 0.5 ×
log10(N50): completeness weight 1, contamination weight 5, N50 weight 0.5, and
zero weights for strain heterogeneity, size, and centrality. A representative is
the best available reconstruction under this score, not necessarily a
high-quality MAG.

The descriptive pre-dRep labels are:

- `NC`: completeness at least 90%, contamination below 5%, and GUNC pass;
- `MQ`: completeness at least 50% and contamination below 10%;
- `LQ`: everything else.

`finalBins_HQ` contains representatives labelled `NC`. It does not test formal
MIMAG rRNA/tRNA criteria and should be described as near-complete.

### Preserve native MAG contigs

Bakta, DefenseFinder, gRodon, and MAG abundance calculations use the native
multi-contig FASTAs in `finalBins`. A validated inventory checkpoint reads the
representative-name list and confirms that it matches the FASTAs in `finalBins`
before dynamically scheduling per-MAG analyses. No artificial pseudochromosomes
are created.

## 3. Viral discovery, correction, and clustering

### geNomad calls

geNomad runs on the at-least-1-kb assembly with score calibration and maximum
FDR 0.05. Its composition follows the `VG` naming convention above. All passing
viral calls are pooled; pooling itself does not remove identical sequences.

### Correct likely assembly concatemers and terminal repeats

Pooled viral contigs are self-aligned with BLASTN and corrected in order:
concatemers first, then direct terminal repeats (DTRs) on the resulting sequence.
`correct_phage_contigs.py` supplies the effective values, overriding the looser
standalone defaults in the two helper scripts:

- self-alignments require at least 95% nucleotide identity;
- concatemer hits must be at least 90% as long as the longest non-self hit;
- the sum of retained hit lengths must cover at least 90% of the contig;
- a forward unit is accepted when rounding `contig length / repeat length`
  gives at least two copies;
- DTR copies must lie within 20 bp of both sequence ends; and
- the longest DTR candidate is used, retaining the 5′ copy and removing the 3′
  copy.

These are cleaning heuristics, not proof that a repeat is artifactual.
Concatemer coverage sums BLAST-hit lengths and can double-count overlapping
hits; correction uses the longest forward hit as unit length and retains the
first repeat-sized interval. Genuine terminal redundancy or tandem structure
could therefore be shortened. Retain and inspect the per-contig CSV reports.

Correction is transactional: every input ID must yield exactly one non-empty
output with consistent lengths and reports. Any contig error fails the rule and
publishes no partial output set. Ambiguous/below-threshold evidence leaves the
sequence unchanged.

CheckV evaluates original viral calls, whereas correction reports describe the
sequences used for clustering and downstream work.
`statistics_viral_dataset.tsv` deliberately combines both views.

### Viral ANI and cluster representatives

All-vs-all BLASTN retains at most 10,000 targets per query. The custom ANI code
rejects HSPs with E-value above 1e-3, calculates alignment-length-weighted mean
identity, and merges HSP coordinates for coverage. Pruning stops when accumulated
(not de-overlapped) query-HSP length reaches the query length or would exceed
110% of it. This can matter for repetitive genomes.

Clusters require at least 95% ANI and 85% coverage of the shorter sequence, with
no minimum for the longer sequence. Clustering is greedy and length-seeded, not
transitive: sequences are considered longest first and unassigned direct
neighbours of a centroid join its cluster.

After membership is fixed, its representative is selected by CheckV class
(`complete` > `high-quality` > `medium-quality` > `low-quality` > undetermined),
then numerical completeness, corrected length, and ascending ID. A missing
CheckV row is an integrity error; unparseable completeness ranks below numerical
values. Downstream analyses use these corrected representatives.

## 4. Biological characterization

### MAG growth estimates

gRodon identifies highly expressed genes from Bakta products matching
`ribosomal protein` or `ribosomal subunit protein` and predicts growth at a fixed
10 °C. The `full` model is used only for representative MAGs labelled `NC`
(at least 90% complete, below 5% contamination, and GUNC pass); all other
representatives use the `partial` model. The selected model is recorded in the
`gRodon_mode` output column. Estimates from fragmented, contaminated, or unusual
MAGs retained by design must still be interpreted with their QC.

### Protein and defense-system annotation

Bakta runs in metagenome mode and preserves MAG contig headers. Pharokka runs in
metagenome mode on viral representatives and retains raw Prodigal outputs.

EmPATHi uses confidence 0.50, favouring sensitivity over the more conservative
0.95 setting. Preserve scores when interpreting individual calls.

DefenseFinder uses `--antidefensefinder` for both MAGs and viruses, so output can
contain defense and anti-defense systems. Viral naming that emphasizes
“antidefense” does not mean defenses were excluded. Tables are joined to
Bakta/Pharokka features by feature type and locus tag; verify enrichment after
annotation-format or tool-version changes.

### Viral lifestyle and host prediction

PhaStyle is applied only to corrected, dereplicated viral representatives.

The custom iPHoP database includes all dRep MAG representatives, including
low-quality representatives, to retain poorly recovered host lineages. GTDB-Tk
bacterial and archaeal de-novo trees use Patescibacteriota and Altiarchaeota as
outgroups. Interpret host calls to poor MAGs alongside their QC and taxonomy in
`statistics_mag_dataset.tsv`.

### Viral assembly-graph context

Assembly-graph context is reported once per viral cluster representative and
per source assembly. A geNomad provirus identifier such as
`contig|provirus_start_end` is mapped to its parent assembly segment. All viral
calls—not only representatives—classify graph segments, so a
non-representative virus is not mislabeled as unclassified.

A GFA component is an undirected connected component formed from all GFA `L`
links. Connectivity uses the full graph, including segments below 1 kb, because
a short segment may genuinely connect longer graph regions. Reported component
counts, sizes, categories, and proportions are restricted to segments of at
least 1 kb. Base-pair denominators use original GFA segment lengths; corrected
viral length is reported separately and does not alter this denominator.

A `viral` segment is the parent segment of any geNomad viral call. A `MAG`
segment occurs in at least one retained pre-dRep MAG. These labels may overlap,
and overlap is explicit, so viral and MAG proportions need not sum to one.
`Unclassified` means neither viral nor assigned to a recovered MAG; it does not
assert that the segment is non-bacterial. Distinct MAG and dRep cluster counts
are reported. The dominant MAG contributes the most ≥1-kb component base pairs,
with lexicographic MAG ID as tie-breaker. A segment assigned to several MAGs
contributes to each candidate and triggers an ambiguity flag.

Left and right neighbours derive from GFA link orientations: for a `+` segment,
entry is left and exit is right; these ends reverse for a `-` segment. Counts
include unique directly linked segments of at least 1 kb.
`left_right_same_mag` is true when MAG sets at both ends intersect, false when
both ends have assignments without an intersection, and `NA` when either end
lacks one. The deepest shared taxonomy is the deepest matching GTDB-Tk prefix
among any left/right MAG pair; an ambiguity flag marks multiple MAGs on either
side. Missing representative segments remain in the report with
`graph_segment_found=false` and graph metrics `NA`.

A separate `all_linked_votus.tsv` report records direct GFA links between viral
segments. Each row contains `votu1_representative`, `votu2_representative`,
`votu1`, and `votu2`. The latter two are original geNomad calls and the former
two are their viral-cluster representatives. When a graph segment corresponds
to several viral calls, the link is expanded to every distinct cross-segment
vOTU pair. Pair order is canonical, reciprocal or repeated GFA links are
deduplicated, and links between different vOTUs in the same viral cluster are
retained.

## 5. Mapping and abundance normalization

Every sample, including controls, maps independently to the representative MAG
set and corrected viral set. Reads require at least 90% identity and 75% of read
length aligned. Viral mapping enables circular-reference handling for reads
crossing the FASTA boundary. Homologous references can still cause multimapping,
so abundance is not guaranteed to be uniquely assigned evidence.

theBIGbam exports trimmed-mean coverage. Feature presence uses a 10% minimum
aligned fraction for MAGs, while viruses retain the tool default (currently
50%). This makes presence less stringent for fragmented MAGs than for viruses.

### USCG normalization

Universal single-copy genes are predicted independently from each sample
assembly. When a predicted gene matches several HMM profiles, only the hit with
the highest HMMER full-sequence score is retained (lowest full-sequence E-value,
then category name, break ties). Read mapping suppresses secondary alignments
and uses the same 90% identity and 75% aligned-length filters. Coverage is
summed within marker category—including distinct genes assigned to the same
category—and the mean and median across categories observed in that sample are
reported. Missing categories are not inserted as zeros. The summary also gives
the number of observed marker categories and the number represented by more
than one predicted gene.

MAG and viral trimmed-mean coverage is divided by sample-specific `MeanUSCG`;
the median is calculated but unused. Factors must be present and positive for
every abundance column. This is USCG-normalized coverage or approximate
genome-equivalent abundance, not a compositional relative abundance. Because
observed markers depend on each assembly, cross-sample comparisons retain an
assembly-depth and community-composition dependency.
