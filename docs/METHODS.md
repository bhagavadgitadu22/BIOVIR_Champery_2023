# Methods

## Key resources table

The tables follow the Cell Press STAR Methods convention. 
Software identifiers are the versions, revisions, or image tags used by this workflow.

### Software and algorithms

| REAGENT or RESOURCE     | SOURCE                                                                                | IDENTIFIER                                                  |
| ----------------------- | ------------------------------------------------------------------------------------- | ----------------------------------------------------------- |
| Snakemake               | [Mölder et al.; Snakemake](https://snakemake.github.io/)                              | v7.32.4                                                     |
| Mamba                   | [mamba-org](https://mamba.readthedocs.io/)                                            | v1.5.6                                                      |
| Python                  | [Python Software Foundation](https://www.python.org/)                                 | v3.10.13; task-specific environments use v3.11.5 or v3.12.1 |
| FastQC                  | [Babraham Bioinformatics](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/) | v0.12.1                                                     |
| cutadapt                | [Martin; cutadapt](https://cutadapt.readthedocs.io/)                                  | v4.6                                                        |
| MultiQC                 | [Ewels et al.; MultiQC](https://multiqc.info/)                                        | v1.19                                                       |
| MEGAHIT                 | [Li et al.; MEGAHIT](https://github.com/voutcn/megahit)                               | v1.2.9                                                      |
| GFA1                    | [GFA1 utilities](https://github.com/lh3/gfa1)                                         | v0.53                                                       |
| DeepMicroClass          | [Hou et al.; DeepMicroClass](https://github.com/chengsly/DeepMicroClass)              | v1.0.3                                                      |
| MetaBAT2                | [Kang et al.; MetaBAT2](https://bitbucket.org/berkeleylab/metabat/)                   | v2.15                                                       |
| COMEBin                 | [Wang et al.; COMEBin](https://github.com/ziyewang/COMEBin)                           | v1.1.0                                                      |
| PyTorch CPU for COMEBin | [PyTorch](https://pytorch.org/)                                                       | resolved by Conda                                           |
| MetaCAT                 | [Liu et al.; MetaCAT](https://github.com/liu-congcong/MetaCAT)                        | v1.0.6                                                      |
| MetaWRAP CheckM2 fork   | [masalgar/metaWRAP](https://github.com/masalgar/metaWRAP)                             | commit `fc04201`                                            |
| MetaWRAP                | [Uritskiy et al.; MetaWRAP](https://github.com/bxlab/metaWRAP)                        | v1.3.2                                                      |
| CheckM2                 | [Chklovski et al.; CheckM2](https://github.com/chklovski/CheckM2)                     | v1.0.1                                                      |
| dRep                    | [Olm et al.; dRep](https://github.com/MrOlm/drep)                                     | v3.6.2                                                      |
| GTDB-Tk                 | [Chaumeil et al.; GTDB-Tk](https://github.com/Ecogenomics/GTDBTk)                     | v2.7.2                                                      |
| geNomad                 | [Camargo et al.; geNomad](https://github.com/apcamargo/genomad)                       | v1.12.0                                                     |
| CheckV                  | [Nayfach et al.; CheckV](https://bitbucket.org/berkeleylab/checkv/)                   | v1.1.1                                                      |
| BLAST+                  | [NCBI](https://blast.ncbi.nlm.nih.gov/doc/blast-help/downloadblastdata.html)          | v2.15.0                                                     |
| Biopython               | [Cock et al.; Biopython](https://biopython.org/)                                      | v1.81                                                       |
| SeqKit                  | [Shen et al.; SeqKit](https://bioinf.shenwei.me/seqkit/)                              | v2.6.1                                                      |
| SeqTK                   | [Li; SeqTK](https://github.com/lh3/seqtk)                                             | v1.4                                                        |
| Prodigal                | [Hyatt et al.; Prodigal](https://github.com/hyattpd/Prodigal)                         | v2.6.3                                                      |
| MetaEuk                 | [Levy Karin et al.; MetaEuk](https://github.com/soedinglab/metaeuk)                   | v7.bba0d80                                                  |
| eggNOG-mapper           | [eggNOG-mapper](https://github.com/eggnogdb/eggnog-mapper)                            | v2.1.13                                                     |
| Pharokka                | [Bouras et al.; Pharokka](https://github.com/gbouras13/pharokka)                      | v1.10.1                                                     |
| CheckAMG                | [CheckAMG](https://github.com/Rounge-lab/CheckAMG)                                    | v1.1.1                                                      |
| DefenseFinder           | [Tesson et al.; DefenseFinder](https://github.com/mdmparis/defense-finder)            | v3.0.0                                                      |
| EmPATHi                 | [Boulay et al.; EmPATHi](https://huggingface.co/AlexandreBoulay/EmPATHi)              | commit `7e9cccc00b29e11db1c0bfa066167e8026ef981c`           |
| PhaStyle                | [PhaStyle](https://github.com/nbrg-ppcu/PhaStyle)                                     | container `obalasz/phastyle:v1.1`                           |
| iPHoP                   | [Roux et al.; iPHoP](https://github.com/simroux/iphop)                                | v1.4.2                                                      |
| GiantHost               | [Qu et al.; GiantHOST](https://github.com/FuchuanQu/GiantHost)                        | commit 393a393                                              |
| gRodon                  | [Weissman et al.; gRodon](https://github.com/jlw-ecoevo/gRodon2)                      | v2.7.2; R v4.3.3                                            |
| minimap2                | [Li; minimap2](https://github.com/lh3/minimap2)                                       | v2.31                                                       |
| SAMtools                | [Danecek et al.; SAMtools](https://www.htslib.org/)                                   | v1.24                                                       |
| CoverM                  | [CoverM](https://github.com/wwood/CoverM)                                             | v0.8.0                                                      |
| BEDTools                | [Quinlan and Hall; BEDTools](https://bedtools.readthedocs.io/)                        | v2.31.1                                                     |
| theBIGbam               | [theBIGbam](https://github.com/bede/thebigbam)                                        | v0.7.0                                                      |
| Pyrodigal               | [Larralde; Pyrodigal](https://github.com/althonos/pyrodigal)                          | v3.6.3.post1                                                |
| HMMER                   | [Eddy; HMMER](http://hmmer.org/)                                                      | v3.4                                                        |

### Deposited data and reference databases

| REAGENT or RESOURCE                 | SOURCE                                                                    | IDENTIFIER                                                                         |
| ----------------------------------- | ------------------------------------------------------------------------- | ---------------------------------------------------------------------------------- |
| Sample and read metadata            | This study                                                                | `data/samples.tsv`                                                                 |
| Co-abundance binning groups         | This study                                                                | `data/binning_groups.tsv`                                                          |
| Universal single-copy gene profiles | [Lopez-Garcia et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC10504350/) | `data/all_USCG.hmm`                                                                |
| GTDB                                | [Genome Taxonomy Database](https://gtdb.ecogenomic.org/)                  | release R232                                                                       |
| CheckV database                     | [CheckV](https://portal.nersc.gov/CheckV/)                                | v1.5                                                                               |
| eggNOG-mapper data                  | [eggNOG-mapper](https://github.com/eggnogdb/eggnog-mapper)                | Install v2-compatible data; set `eggnog_mapper.database`                           |
| MetaEuk protein reference           | [MetaEuk](https://github.com/soedinglab/metaeuk)                          | User-supplied eukaryotic protein FASTA/MMseqs2 sequence DB; set `metaeuk.database` |
| iPHoP reference database            | [iPHoP](https://bitbucket.org/srouxjgi/iphop/src/main/)                   | `Jun_2025_pub_rw`                                                                  |
| CheckAMG database                   | [CheckAMG](https://github.com/Rounge-lab/CheckAMG)                        | `CheckAMG_db_v1_20260128`                                                          |
| CheckM2 database                    | [CheckM2](https://github.com/chklovski/CheckM2)                           | `uniref100.KO.1.dmnd`                                                              |
| geNomad database                    | [geNomad](https://github.com/apcamargo/genomad)                           | v1.9                                                                               |
| Pharokka database                   | [Pharokka](https://github.com/gbouras13/pharokka)                         | v1.8                                                                               |
| DefenseFinder models                | [DefenseFinder](https://github.com/mdmparis/defense-finder)               | updated at execution; mutable                                                      |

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
supply dRep genomeInfo. No pre-dRep taxonomy classification is performed.
After dRep, `gtdbtk_prokaryotic_representatives` runs `classify_wf` on
prokaryotic `finalBins` only. `prokaryotic_mag_taxonomy` combines the bacterial
and archaeal summaries into `final_mag_dataset/prokaryotic_MAG_taxonomy.tsv`,
retaining GTDB-Tk classification details and warnings. There is one row per
representative; genomes absent from the summaries are marked `Not_in_summary`.
The table is separate from `final_MAG_report.tsv` and included in `mag_analysis`
and the output manifest. The de novo trees remain dedicated to iPHoP.

dRep applies the shared quality
thresholds to these scores before clustering, using inclusive minimum
completeness and maximum contamination boundaries, as does `Pass_QC`.
dRep uses 95% secondary ANI (`-sa 0.95`) and 30% minimum overlap
(`-nc 0.30`). Low overlap accommodates incomplete genomes, but clusters based on
a small shared fraction need more caution than near-complete comparisons.

`final_MAG_report.tsv` retains all CheckM2 values, quality
level, N50, intactness, configured `Pass_QC`, dRep cluster, cluster representative,
and cluster size for every candidate MAG. `Representation` distinguishes
`Representative`, `Cluster_member`, and `Filtered_by_dRep` rows. Only selected
representatives are copied to `finalBins`. GFA reports use the clustered rows.
No separate statistics table, pre-dRep report, or representative-name list is
produced; downstream MAG IDs and FASTA paths come from the representative inventory.

dRep representative scoring is completeness - 5 × contamination + 0.5 ×
log10(N50): completeness weight 1, contamination weight 5, N50 weight 0.5, and
zero weights for strain heterogeneity, size, and centrality. A representative is
the best available reconstruction under this score, not necessarily a
high-quality MAG.

The descriptive final-report labels use fixed definitions, independently of the
configurable `Pass_QC` thresholds:

- `NC`: completeness at least 90%, contamination below 5%;
- `MQ`: completeness at least 50% and contamination below 10%;
- `LQ`: everything else.

`finalBins` contains all dRep representatives, with quality labels retained in
`final_MAG_report.tsv`. No separate near-complete dataset is generated.

### Preserve native MAG contigs

MAG analysis uses both prokaryotic and eukaryotic final representatives. The
`combined_mag_inventory` checkpoint combines their existing inventories into
`final_mag_dataset/combined/representative_MAG_inventory.tsv` with columns
`MAG`, `FASTA`, `Genome_type`, and `Source_FASTA`. An empty eukaryotic inventory
is supported. Nonrepresentative cluster members are excluded.

The checkpoint creates analysis FASTAs in `combined/bins`, prefixing each native
contig ID with `<MAG>_`. This avoids collisions when whole recovered bins share
contigs. Original final-bin files and sequence content remain unchanged; contigs
are never joined. Annotation and coverage mapping use the same analysis copies.
iPHoP and its GTDB-Tk database preparation continue to use prokaryotic `finalBins` only.

### Recover eukaryotic candidates rejected by MetaWRAP

`build_eukaryotic_mag_dataset` starts from the original MetaBAT2, COMEBin, and
MetaCAT bins, before prokaryotic quality selection. A candidate must contain at
least one contig absent from the union of MetaWRAP-selected bins for its assembly
and have `Hard_fraction_Eukaryote > 0.5` in the raw-bin DeepMicroClass domain
report. This is a length-weighted hard assignment across the whole bin;
EukaryoteVirus, missing predictions, and ties do not count as Eukaryote.
The fraction threshold is configured by `eukaryotic_mags.min_eukaryote_fraction`.
The overlap policy is `any_unrepresented`; `zero_overlap` can be selected to
require that no contigs occur in the selected MetaWRAP bins.

This contig-based definition is an operational recovery criterion, not a record
of MetaWRAP's internal rejection decisions. Partially represented bins remain
intact, including shared contigs. There is no separate inclusion of dRep rejects
or nonrepresentatives, and unbinned contigs are not recovered. The selection table
records all raw bins, their MetaWRAP overlap, Eukaryote fraction, and selection.

Eukaryotic candidate names use `<assembly>_<binner>_<original_bin_ID>`, where
binner is `metabat2`, `comebin`, or `metacat`. This distinguishes identically
named raw bins from different binners. Dotted IDs and the full original bin name
are preserved; duplicate IDs within a binner cause an error. Prokaryotic MAGs
retain `<assembly>_<original_bin_ID>` because they come from MetaWRAP outputs.
EukCC runs in folder mode once per assembly, with bin merging disabled. The
preparation step joins each assembly's selection report, candidate FASTAs, and
native EukCC results (`eukcc.csv` or `eukcc.tsv`). Missing-marker and unassessed
bins remain in the report without invented quality scores; estimates from
`bad_quality.csv` are recorded as low marker support and excluded from dRep.
Unexpected tool failures or unmatched candidate/result names stop the job.
All assessed bins are pooled in `qc/all_assessed_bins`, including those below
the configured quality thresholds, and their scores are supplied through dRep
`--genomeInfo`. CheckM is not run for these genomes. No per-bin inventory or
recorded exit-code files are required.

Candidates must satisfy EukCC completeness >= `eukaryotic_mags.completeness`
and contamination <= `eukaryotic_mags.contamination` (defaults: 30 and 10).
This retains partial eukaryotic MAGs with 30–<50% completeness; these do not meet
the 50% completeness threshold used for the medium-quality subset.
dRep applies these inclusive thresholds, as in the prokaryotic branch.
Separate `eukaryotic_drep` settings default to 95% ANI and 30% overlap. They are
operational similarity thresholds, not universal eukaryotic species boundaries.
Representative scoring uses completeness - 5 × contamination + 0.5 × log10(N50),
as in the prokaryotic branch. The same default dRep minimum length of 50 kb
also applies. `Pass_QC` describes EukCC quality thresholds; an assessed bin
excluded by dRep is labeled `Filtered_by_dRep` in the final report.

Outputs live under `<results_dir>/bins/eukaryotic/`. `candidates/{assembly}/selection.tsv`
records all raw bins per assembly; `qc/EukCC_report.tsv` records all assessed or unassessed
candidates. `<results_dir>/bins/final_mag_dataset/` contains `finalEukaryoticBins`
and the all-candidate `final_eukaryotic_MAG_report.tsv`. The separate
`representative_eukaryotic_mag_inventory` checkpoint writes MAG IDs and FASTA
paths to `bins/final_mag_dataset/representative_eukaryotic_MAG_inventory.tsv`.
No separate statistics or names file is produced. Empty datasets produce empty directories and header-only tables;
a single passing bin is retained directly. `dRep/run_status.tsv` distinguishes
empty and singleton shortcuts from an actual dRep run.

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

Prodigal in metagenome mode predicts prokaryotic genes; MetaEuk predicts
intron-aware eukaryotic genes using the configured protein reference. Both outputs
are normalized to matching `<MAG>_CDS_<number>` identifiers in protein FASTA,
coding nucleotide FASTA, and GFF. MetaEuk CDS segments retain their coordinates
and share transcript parents. GFFs embed the full contig sequences, including
contigs with no genes.

eggNOG-mapper annotates both protein sets with DIAMOND. Its annotation columns
are retained as `eggnog_*` CDS qualifiers; descriptions provide `product`.
DefenseFinder uses the same protein IDs and enriches these GFFs for theBIGbam.
MAG proteins are split into up to 100 nonempty shards balanced by total amino-acid
count, keeping all proteins from each MAG together. Shard results are validated
and combined into the MAG-wide systems and genes tables.
The configured eggNOG database directory and MetaEuk protein reference must be
installed before running `mag_analysis`; the example paths are not downloaded
automatically.

### MAG growth estimates

gRodon2 is pinned to version 2.7.2, revision
`caf67cf2bc2503d1d90c8b198c986f3d0e8b43d8`. Highly expressed genes are selected
by ID from eggNOG descriptions matching ribosomal proteins, excluding descriptions
of modifying enzymes and assembly factors. gRodon receives coding nucleotide
sequences (spliced for eukaryotes), not genomic sequence or proteins.
Prokaryotic representatives labelled `NC` use `full`; other prokaryotic
representatives use `partial`. Eukaryotic representatives use `eukaryote`.
`grodon.temperature` sets the assumed optimal growth temperature (default 10 °C;
`none` is allowed). This is an OGT assumption, not a measured sample temperature.
Outputs include genome type, QC, model, ribosomal-gene count, temperature, and
estimate status. No identified ribosomal genes yields an explicit missing estimate.
The combined table is `bins/mag_characteristics/grodon/all_grodon.csv`, merged by
column name to accommodate model-specific outputs. Estimates from incomplete
MAGs should be interpreted with their QC and marker counts.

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
The custom iPHoP database incorporates all dRep MAG representatives to the GTDB database. That includes low-quality representatives, to retain poorly recovered host lineages. GTDB-Tk bacterial and archaeal de-novo trees use Patescibacteriota and Altiarchaeota as outgroups. 

GiantHost is used for eukaryotic host predictions.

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

### Binned viral candidates and detection audit

Raw bins from MetaBAT2, COMEBin, and MetaCAT are selected when the sum of the two length-weighted hard viral domain fractions exceeds 0.5. Selection does not depend on MetaWRAP acceptance. Whole bins are retained and named with assembly, binner, and original bin ID. Contigs are concatenated in source FASTA order using configurable N gaps (default 100 bp), without assuming physical adjacency. Native and joined lengths, inserted Ns, native contig N50, and a coordinate map are reported separately.

Collection and N-gap joining are implemented in `collect_viral_bins.py` and
`merge_viral_bins.py`. Snakemake rules invoke CheckV, geNomad, BLAST, the shared
ANI scripts, and seqtk directly; `build_binned_viral_statistics.py` joins their
results. As in the contig viral workflow, the analysis rules expect nonempty input FASTAs.

CheckV and geNomad assess the joined sequences; geNomad provirus extraction is disabled to preserve whole-bin identifiers. BLAST/ANI clustering uses the existing viral clustering implementation (default ANI >=95%, target coverage >=85%, query coverage >=0%). Representatives are ranked by CheckV quality, completeness, joined length, and ID. Joined lengths, including artificial gaps, enter these tools and coverage calculations; joining is a dataset representation rather than evidence of a complete viral genome. No circular-correction stage runs on this branch. Every selected bin, including nonrepresentative members, remains in its statistics table.

The bin report counts original contigs assigned uniquely to either viral class by DeepMicroClass, contigs detected by geNomad, and their intersection. Multiple geNomad provirus hits on the same parent count once. Hard fractions use native sequence lengths; counts are unweighted. The separate contig detection audit uses the requested inclusive sum-of-viral-scores threshold >=0.5 instead of hard assignment. Raw DeepMicroClass scores are reported without normalization. Its union with geNomad hits is collapsed to parent-contig IDs and annotated with the parent's taxonomy and marker count. The geNomad provirus flag indicates at least one detected provirus region in that parent.

Taxonomic marker counts are geNomad `n_genes_with_taxonomy` (genes with non-root taxonomic assignments), not viral hallmark counts. Taxonomy is read from `lineage`; whole-contig and provirus taxonomy tables are pooled so extracted proviruses receive their own taxonomy and marker counts in the contig statistics. A sequence absent from these completed taxonomy tables has zero taxonomic markers; missing DeepMicroClass scores are reported as NA.

### Eukaryotic representative taxonomy

MetaEuk `taxtocontig` replaces EUKulele for final eukaryotic representatives.
Gene prediction and taxonomy share a persistent MMseqs2 contig database created
with `--shuffle 0`. Native `.fas` and `.headersMap.tsv` outputs are retained;
the normalized CDS identifiers used for functional annotation are not passed to
taxonomy. Changing to this persistent database requires rerunning existing
MetaEuk predictions so header-map contig keys remain consistent.

`metaeuk.database` must point to a taxonomy-enabled MMseqs2 protein database,
including `_mapping` and `_taxonomy` companion files. The default is
`mmseqs2/UniRef90_Eukaryota`, prepared externally using `filtertaxseqdb` with
`--taxon-list 2759`. No reference download is performed by the workflow.
A shared `taxonomyreport` exports reference taxids, ranks, names, and ancestry
for MAG consensus. MetaEuk performs a fresh protein taxonomy search using
`taxonomy_lca_mode` (default 2), taxid lineages, and `taxonomy_majority` (default
0.5). Native protein and contig reports remain under `bins/taxonomy/metaeuk/<MAG>`.
Contig voting uses MetaEuk's native aggregation; MAG voting gives each classified
predicted protein one vote.

The collector chooses the deepest non-root node supported by at least the
configured fraction of classified proteins. A protein supports its assigned node
and ancestors, never descendants; broader assignments remain in the denominator.
The majority must be greater than 0.5 and at most 1, preventing incompatible
branches from simultaneously qualifying. Unclassified predictions do not vote,
but contribute to total proteins and the reported classified fraction.

`eukaryotic_MAG_taxonomy.tsv` retains one row per representative and the EukCC
lineage. It reports the consensus lineage, NCBI taxid, assigned rank, status,
total/classified/supporting protein counts and fractions, classified contigs, and
contigs assigned to incompatible branches. Contigs assigned to broader ancestors
are unresolved rather than conflicting. No proteins or insufficient non-root
support produces an unclassified MAG. With no eukaryotic representatives,
taxonomy searches and reference reporting are skipped and a header-only table is
produced. The existing `mag_analysis` target and output manifest retain this report.

This replaces EUKulele's reference taxonomy with NCBI taxonomy and changes the
report columns. An eukaryote-only search reference cannot independently establish
absence of prokaryotic contamination. The consensus threshold describes agreement
among classified predictions, not a calibrated confidence in a species label;
review classified fractions and conflicting contigs alongside assignments.

### Temporary files

The workflow creates `RESULTS_DIR/tmp` and exports its absolute path as `TMPDIR`,
`TMP`, and `TEMP` for shell jobs and their subprocesses. Tools that respect these
variables, including Python tempfile and `mktemp`, use this directory. Explicit
scratch paths are placed underneath it: eggNOG-mapper uses `tmp/eggnog/<MAG>`
through `--temp_dir`, MetaEuk uses `tmp/metaeuk/<MAG>/predict` and `taxonomy`, and
Apptainer image preparation uses `tmp/apptainer`. Tool cleanup behavior is
retained; failed jobs can leave scratch files here. Atomic output staging stays
beside its destination so final publication remains on the same filesystem.
