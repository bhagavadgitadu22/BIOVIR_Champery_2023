# Methods

## Key resources table

The tables follow the Cell Press STAR Methods convention. 
Software identifiers are the versions, revisions, or image tags used by this workflow.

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
| DeepMicroClass | [Hou et al.; DeepMicroClass](https://github.com/chengsly/DeepMicroClass) | v1.0.3 |
| MetaBAT2 | [Kang et al.; MetaBAT2](https://bitbucket.org/berkeleylab/metabat/) | v2.15 |
| COMEBin | [Wang et al.; COMEBin](https://github.com/ziyewang/COMEBin) | v1.1.0 |
| PyTorch CPU for COMEBin | [PyTorch](https://pytorch.org/) | resolved by Conda |
| MetaCAT | [Liu et al.; MetaCAT](https://github.com/liu-congcong/MetaCAT) | v1.0.6 |
| MetaWRAP CheckM2 fork | [masalgar/metaWRAP](https://github.com/masalgar/metaWRAP) | commit `fc04201` |
| MetaWRAP | [Uritskiy et al.; MetaWRAP](https://github.com/bxlab/metaWRAP) | v1.3.2 |
| CheckM2 | [Chklovski et al.; CheckM2](https://github.com/chklovski/CheckM2) | v1.0.1 |
| dRep | [Olm et al.; dRep](https://github.com/MrOlm/drep) | v3.6.2 |
| GTDB-Tk | [Chaumeil et al.; GTDB-Tk](https://github.com/Ecogenomics/GTDBTk) | v2.7.2 |
| geNomad | [Camargo et al.; geNomad](https://github.com/apcamargo/genomad) | v1.12.0 |
| CheckV | [Nayfach et al.; CheckV](https://bitbucket.org/berkeleylab/checkv/) | v1.1.1 |
| BLAST+ | [NCBI](https://blast.ncbi.nlm.nih.gov/doc/blast-help/downloadblastdata.html) | v2.15.0 |
| Biopython | [Cock et al.; Biopython](https://biopython.org/) | v1.81 |
| SeqKit | [Shen et al.; SeqKit](https://bioinf.shenwei.me/seqkit/) | v2.6.1 |
| SeqTK | [Li; SeqTK](https://github.com/lh3/seqtk) | v1.4 |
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

### Deposited data and reference databases

| REAGENT or RESOURCE | SOURCE | IDENTIFIER |
| --- | --- | --- |
| Sample and read metadata | This study | `data/samples.tsv` |
| Co-abundance binning groups | This study | `data/binning_groups.tsv` |
| Universal single-copy gene profiles | [Lopez-Garcia et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC10504350/) | `data/all_USCG.hmm` |
| GTDB | [Genome Taxonomy Database](https://gtdb.ecogenomic.org/) | release R232 |
| CheckV database | [CheckV](https://portal.nersc.gov/CheckV/) | v1.5 |
| Bakta database | [Bakta](https://github.com/oschwengers/bakta) | v6 |
| iPHoP reference database | [iPHoP](https://bitbucket.org/srouxjgi/iphop/src/main/) | `Jun_2025_pub_rw` |
| CheckAMG database | [CheckAMG](https://github.com/Rounge-lab/CheckAMG) | `CheckAMG_db_v1_20260128` |
| CheckM2 database | [CheckM2](https://github.com/chklovski/CheckM2) | `uniref100.KO.1.dmnd` |
| geNomad database | [geNomad](https://github.com/apcamargo/genomad) | v1.9 |
| Pharokka database | [Pharokka](https://github.com/gbouras13/pharokka) | v1.8 |
| DefenseFinder models | [DefenseFinder](https://github.com/mdmparis/defense-finder) | updated at execution; mutable |

DefenseFinder runs `defense-finder update`, so its model release is mutable. 
A versioned software package does not by itself freeze its separately downloaded database.

## 1. Read preprocessing and assembly

- Cutadapt retains read pairs whose reads satisfy the 50 bp minimum length.
- MEGAHIT assemblies are converted through FASTG/GFA and filtered with SeqKit. 
Only contigs of at least 1,000 bp enter MAG reconstruction and viral detection.
- Contigs of at least 1000 bp are classified per sample with DeepMicroClass. Proportion of reads mapping to each category of contigs is reported 
(categories: `Eukaryote`, `EukaryoteVirus`, `Plasmid`, `Prokaryote`, `ProkaryoteVirus`, `Unclassified`, `Unmapped`).
- Control samples (they contain `Control` in their name) are excluded from MAG reconstruction and viral discovery but are retained for abundance mapping.

## 2. MAG reconstruction and selection

### Co-abundance groups

Assemblies are made per sample, but the BAMs listed for each assembly in
`data/binning_groups.tsv` are jointly supplied to the binners. These manual
groups determine which samples contribute differential coverage; they do not
co-assemble their reads. Changing them can change recovered MAGs.

MetaBAT2, COMEBin, and MetaCAT bins are reconciled with a pinned CheckM2-enabled
MetaWRAP fork. MetaWRAP and dRep share `metawrap.completeness` and
`metawrap.contamination` in `config/config.yaml` (currently 50% minimum
completeness and 10% maximum contamination).

### Quality filtering and dRep clustering

Refined bins are reassessed with CheckM2. The combined CheckM2 scores directly
supply dRep genomeInfo, allowing dereplication and GTDB-Tk classification to run
independently. GTDB-Tk classifies all refined bins, including nonrepresentatives;
taxonomy and quality are joined in the reports. dRep applies the shared quality
thresholds to these scores before clustering, using inclusive minimum
completeness and maximum contamination boundaries, as does `Pass_QC`.
dRep uses 95% secondary ANI (`-sa 0.95`) and 30% minimum overlap
(`-nc 0.30`). Low overlap accommodates incomplete genomes, but clusters based on
a small shared fraction need more caution than near-complete comparisons.

`statistics_mag_dataset.tsv` retains CheckM2 values, GTDB-Tk taxonomy, quality
level, N50, intactness, configured `Pass_QC`, dRep cluster, cluster representative,
and cluster size for each MAG retained in a dRep cluster, including selected
representatives and nonrepresentative members. Bins excluded by dRep are omitted
from this table; their QC metadata remain in the pre-dRep report and in
`final_MAG_report.tsv`, where they are marked `Filtered_by_dRep`. Only selected representatives are copied to `finalBins`.

dRep representative scoring is completeness - 5 × contamination + 0.5 ×
log10(N50): completeness weight 1, contamination weight 5, N50 weight 0.5, and
zero weights for strain heterogeneity, size, and centrality. A representative is
the best available reconstruction under this score, not necessarily a
high-quality MAG.

The descriptive pre-dRep labels use fixed definitions, independently of the
configurable `Pass_QC` thresholds:

- `NC`: completeness at least 90%, contamination below 5%;
- `MQ`: completeness at least 50% and contamination below 10%;
- `LQ`: everything else.

`finalBins` contains all dRep representatives, with quality labels retained in
`final_MAG_report.tsv`. No separate near-complete dataset is generated.

### Preserve native MAG contigs

Bakta, DefenseFinder, gRodon, and MAG abundance calculations use the native
multi-contig FASTAs in `finalBins`. A validated inventory checkpoint reads the
FASTAs in `finalBins` and checks for empty inventories and duplicate or unsafe MAG names
before dynamically scheduling per-MAG analyses. No artificial pseudochromosomes
are created.

## 3. Viral discovery, correction, and clustering

### geNomad calls

geNomad runs on contigs longer than 1,000 bp with score calibration and maximum FDR 0.05. 
Samples whose name contain `VG` use geNomad's `virome` composition; all others use `metagenome`.

### Correct likely assembly concatemers and terminal repeats

Among viral contigs detected per sample, a correction is applied to break concatemers 
and direct terminal repeats (DTRs). One one viral copy and one terminal repeat are conserved.
`correct_phage_contigs.py` contains both correction algorithms and uses these
values:

- self-alignments require at least 95% nucleotide identity;
- concatemer hits must be at least 90% as long as the longest hit;
- the sum of retained hit lengths must cover at least 90% of the contig 
(overlapping or duplicated alignments contribute each query position at most once);
- a forward unit is accepted when rounding `contig length / repeat length` gives at least two copies;
- DTR copies must lie within 20 bp of both sequence ends; and
- the longest DTR candidate is used, retaining the 5′ copy and removing the 3′ copy.

These are cleaning heuristics, not proof that a repeat is artifactual.
Correction uses the longest forward hit as unit length and retains the first repeat-sized
interval. Genuine terminal redundancy or tandem structure could therefore be shortened.

Corrected contigs are used for lifestyle prediction, protein annotation, and abundance mapping. The
original contigs are retained for dereplication, CheckV completeness and quality assessment.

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
then numerical completeness, corrected length, and ascending ID.
Downstream analyses use these corrected representatives.

## 4. Biological characterization

### MAG protein annotation

TO-CHECK
Bakta runs in metagenome mode and preserves MAG contig headers. 

### MAG growth estimates

TO-CHECK
gRodon identifies highly expressed genes from Bakta products matching
`ribosomal protein` or `ribosomal subunit protein` and predicts growth at a fixed
10 °C. The `full` model is used only for representative MAGs labelled `NC`
(at least 90% complete, below 5% contamination); all other
representatives use the `partial` model. The selected model is recorded in the
`gRodon_mode` output column. Estimates from fragmented, contaminated, or unusual
MAGs retained by design must still be interpreted with their QC.

### Viral lifestyle

For phage lifestyle prediction, PhaStyle is applied to corrected, dereplicated viral representatives.

### Viral protein annotation

Viral contigs are annotated with pharokka, Empathi, DefenseFinder, and CheckAMG. 
Pharokka runs in metagenome mode on viral representatives and retains raw Prodigal outputs.
The Pharokka protein FASTA is used for all downstream viral annotation.
EmPATHi uses confidence 0.50, favouring sensitivity over the more conservative
0.95 setting. Preserve scores when interpreting individual calls.
Auxiliary metabolic genes are detected with CheckAMG using the annotate module only.

DefenseFinder uses `--antidefensefinder` for both MAGs and viruses. The viral
proteins are divided among 100 groups (keeping all proteins from a viral contig within one group).

An enriched annotation file is produced combining Pharokka, Empathi, CheckAMG, and DefenseFinder results.

### Host prediction

TO-CHECK
The custom iPHoP database incorporates all dRep MAG representatives to the GTDB database
That includes low-quality representatives, to retain poorly recovered host lineages. 
GTDB-Tk bacterial and archaeal de-novo trees use Patescibacteriota and Altiarchaeota as outgroups. 

### Viral assembly-graph context

Assembly graphs are summarized in three normalized tables: one row per graph
component, one row per viral call, and one row per connected pair of viral
calls. Components and shortest paths use the complete undirected graph, while
GFA orientation is retained for viral endpoint annotations. Segment-category
and bp summaries use a fixed 1,000-bp threshold. All viral calls, including
non-representatives and proviruses, are retained in the per-virus analysis.

The exact calculation and intended interpretation of every output column are
documented in [GFA_ANALYSIS.md](GFA_ANALYSIS.md). This includes category
overlap, multi-MAG ambiguity, the 50%-bp majority-taxonomy rule, self-link
semantics, shortest-path tie handling, and limitations of biological inference.

## 5. Mapping and abundance normalization

Every sample, including controls, maps independently to the representative MAG
set and representative corrected viral set. Reads require at least 90% identity and 75% of read
length aligned. Viral mapping enables circular-reference handling for reads
crossing the FASTA boundary.

Enriched annotation files and mapping BAMs are used to generate a theBIGbam database for both MAGs and viral contigs.
Feature presence uses a 10% minimum aligned fraction for MAGs, while viruses retain the tool default (currently
50%). This makes presence less stringent for fragmented MAGs than for viruses.
This database is used to generate abundance tables per MAG and viral contig, and to analyze abundances per gene as well.

### Viral and MAG abundances

A trimmed-mean coverage table for both MAGs and viral contigs is exported from theBIGbam database 
(removing the top and bottom 5% of values). 

A normalised abundance table is also generated using Universal single-copy genes (USCG) abundances per samples.
Universal single-copy genes (USCG) are predicted independently from each sample
assembly using HMM models with --cut_ga. When a predicted gene matches several HMM profiles, 
only the hit with the highest HMMER full-sequence score is retained 
(using lowest full-sequence E-value and then category name to break ties). 
Selected nucleotide marker sequences from all sample assemblies are pooled into one shared catalog.
Exact duplicate sequences are removed within each USCG category using `seqkit rmdup -s -P`,
merging eukaryotic and prokaryotic aliases for five categories before deduplication.
Non-identical variants are retained. Catalog IDs are unique across samples, and the metadata
records each representative's category, length, source sample and original gene ID.
Every sample is mapped competitively against the same single-part minimap2 index, including
samples whose own assemblies yielded no USCG hits. Only mapped primary alignments are retained;
reads above 90% identity and 75% aligned length pass the existing CoverM filters.
USCG category abundance is the sum of mean reference depths (mapped bases divided by each
reference's length), with no contig-end exclusion or per-reference breadth threshold.
This preserves coverage distributed among homologous reference variants. The median across
categories with positive coverage is the sample-specific normalization factor.
The summary records detected categories, categories recruiting reads to multiple reference
variants, mapped marker reads (paired ends counted separately), and length-weighted catalog
breadth. Catalog breadth is a QC metric and is not used to filter variants or normalize abundance.
If no sample yields a marker, catalog construction fails. Samples with no qualifying marker coverage
receive `NA` normalization factors and normalized abundances.

### Mapping patterns

Gene abundances are exported from theBIGbam using `thebigbam analysis cds-mapping-patterns`.
Only viral contigs and MAGs with a minimum trimmed-mean coverage of 10 are included in the analysis 
(prior to USCG normalization).
