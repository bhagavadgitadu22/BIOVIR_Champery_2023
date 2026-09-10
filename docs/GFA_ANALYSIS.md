# GFA assembly-graph reports

The workflow treats each GFA `S` record as a segment and each unique unordered
pair in an `L` record as an undirected graph edge. Repeated and reciprocal `L`
records are deduplicated. A self-link is retained as one graph edge, but is not
counted as a viral–viral or viral–MAG edge. Link orientation is retained
separately to identify the segment end used by a path.

Connected components use the complete graph, including segments shorter than
1 kb. Columns ending in `_ge_1kb` then restrict summaries to segments whose
original GFA length is at least 1,000 bp. Viral correction lengths do not alter
GFA segment lengths or component denominators.

A segment is viral when it is the parent segment of any geNomad viral call. A
segment is MAG-associated when it occurs in at least one retained pre-dRep MAG.
These categories can overlap. “Unclassified” means neither viral nor
MAG-associated; it does not establish a biological domain.

## `all_gfa_components.tsv`

Produced by `gfa_component_characteristics`, this report contains one row for
every connected component in every sample GFA, including isolated and
virus-free components. `component_id` is the lexicographically smallest segment
identifier in the component; it is a deterministic label created by the
workflow, not a field stored in the GFA.

| Column | Calculation | Purpose |
|---|---|---|
| `sample` | Source assembly/sample identifier. | Links the component to its GFA. |
| `component_id` | Lexicographically smallest segment ID in the connected component. | Stable within a fixed GFA; not a biological identifier. |
| `graph_segment_count` | Number of all segments in the component. | Describes total graph complexity. |
| `graph_bp` | Sum of original lengths of all component segments. | Gives unfiltered component size. |
| `graph_link_count` | Number of unique undirected edges internal to the component, including self-links once. | Describes graph connectivity. |
| `segments_ge_1kb` | Component segments at least 1,000 bp long. | Denominator count for filtered category summaries. |
| `bp_ge_1kb` | Sum of lengths of component segments at least 1,000 bp long. | Denominator for filtered bp proportions. |
| `viral_segments_ge_1kb` | Eligible segments matching at least one viral call. | Measures viral representation. |
| `viral_bp_ge_1kb` | Eligible bp in viral segments. | Measures viral sequence contribution. |
| `viral_bp_proportion_ge_1kb` | `viral_bp_ge_1kb / bp_ge_1kb`. | Compares viral contribution across components. |
| `mag_segments_ge_1kb` | Eligible segments assigned to at least one MAG. | Measures recovered MAG representation. |
| `mag_bp_ge_1kb` | Eligible bp in MAG-associated segments, counted once per segment. | Measures recovered MAG sequence contribution. |
| `mag_bp_proportion_ge_1kb` | `mag_bp_ge_1kb / bp_ge_1kb`. | Compares MAG contribution across components. |
| `unclassified_segments_ge_1kb` | Eligible segments that are neither viral nor MAG-associated. | Exposes graph sequence not classified by these datasets. |
| `unclassified_bp_ge_1kb` | Eligible bp in unclassified segments. | Quantifies unclassified sequence. |
| `unclassified_bp_proportion_ge_1kb` | `unclassified_bp_ge_1kb / bp_ge_1kb`. | Compares unclassified contribution. |
| `viral_mag_overlap_segments_ge_1kb` | Eligible segments classified both viral and MAG-associated. | Makes category overlap explicit. |
| `viral_mag_overlap_bp_ge_1kb` | Eligible bp in the viral–MAG overlap. | Explains why viral and MAG proportions may sum above one. |
| `viral_viral_link_count` | Unique non-self graph edges whose two endpoints are viral segments. | Identifies direct viral graph adjacency. |
| `viral_mag_link_count` | Unique non-self edges with a viral endpoint and a MAG-associated endpoint. | Identifies direct viral–MAG graph adjacency; it is not proof of a host. |
| `mag_count` | Number of distinct MAG IDs represented by eligible component segments. | Shows how many MAG bins intersect the component. |
| `drep_cluster_count` | Number of distinct dRep clusters among those MAGs. | Distinguishes redundant bins from distinct MAG clusters. |
| `multi_mag_ambiguity` | `true` if more than one MAG occurs or any segment is assigned to multiple MAGs. | Warns against interpreting the component as one unambiguous MAG. |
| `dominant_mag` | MAG with the greatest eligible component bp; lexical MAG ID breaks ties. | Supplies the strongest MAG candidate without hiding alternatives. |
| `dominant_mag_segments_ge_1kb` | Eligible component segments assigned to the dominant MAG. | Shows support by segment count. |
| `dominant_mag_bp_ge_1kb` | Eligible component bp assigned to the dominant MAG. | Shows support by sequence length. |
| `dominant_mag_bp_proportion_ge_1kb` | Dominant-MAG bp divided by all eligible component bp. | Quantifies dominance. |
| `dominant_mag_drep_cluster` | dRep cluster of `dominant_mag`. | Connects the candidate to MAG dereplication. |
| `dominant_mag_representative` | Representative recorded for the dominant MAG’s dRep cluster. | Connects the candidate to representative-based analyses. |
| `dominant_mag_taxonomy` | GTDB-Tk taxonomy of the dominant MAG. | Provides taxonomic context. |
| `majority_taxonomic_rank_50pct` | Deepest GTDB rank at which one taxon accounts for at least 50% of `bp_ge_1kb`. | Reports component-wide majority resolution. |
| `majority_taxon_50pct` | Taxon satisfying the preceding criterion. | Gives the majority lineage. |
| `majority_taxon_bp_ge_1kb` | Eligible bp supporting the majority taxon at the selected rank. | Shows absolute taxonomic support. |
| `majority_taxon_bp_proportion_ge_1kb` | Majority-taxon bp divided by `bp_ge_1kb`. | Shows relative taxonomic support. |

For majority taxonomy, a segment assigned to several MAGs contributes once at
a rank only when every assigned MAG has the same classified taxon at that rank.
The denominator remains all component bp at least 1 kb, including viral and
unclassified sequence. Therefore a component can legitimately have no taxon
reaching 50%, reported as `NA`.

## `all_gfa_component_vs_virus.tsv`

Produced by `gfa_component_vs_virus`, this report contains one row per viral
call in its source assembly, including non-representatives and multiple
proviruses extracted from one parent segment. A provirus identifier is mapped
to the GFA by removing its `|provirus...` suffix and sample prefix.

| Column | Calculation | Purpose |
|---|---|---|
| `sample` | Source assembly/sample identifier. | Links the call to its GFA. |
| `virus_id` | Original viral-call identifier. | Primary row identifier. |
| `cluster_representative` | Representative ID of the vOTU’s viral cluster. | Connects non-representatives to representative analyses. |
| `is_cluster_representative` | Whether `virus_id` equals its cluster representative. | Allows representative-only filtering without discarding rows. |
| `parent_segment` | GFA segment inferred after removing sample prefix and any provirus suffix. | Records which assembly node was queried. |
| `graph_segment_found` | Whether `parent_segment` occurs in a GFA `S` record. | QC for identifier and assembly-version consistency. |
| `viral_length_original_bp` | Original viral length from viral statistics. | Describes the called viral region before correction. |
| `viral_length_corrected_bp` | Viral length after repeat correction. | Describes the retained viral sequence; it is not used for graph denominators. |
| `component_id` | Connected-component label for the parent segment. | Joins this report to `all_gfa_components.tsv`. |
| `parent_segment_has_self_link` | Whether the GFA contains a self-edge for the parent segment. | Reports graph circularity evidence, not proof of biological circularity. |
| `direct_graph_link_count` | Number of unique other segments directly adjacent to the parent; self-link excluded. | Measures local graph degree. |
| `direct_viral_viral_link_count` | Direct neighboring segments classified as viral. | Measures immediate viral adjacency. |
| `direct_viral_mag_link_count` | Direct neighboring segments associated with at least one MAG. | Measures immediate viral–MAG adjacency. |
| `parent_segment_mags` | Semicolon-separated MAGs containing the parent segment, or `NA`. | Detects viral calls embedded in recovered MAG contigs. |
| `parent_segment_mag_count` | Number of MAGs in `parent_segment_mags`. | Quantifies assignment ambiguity at the parent. |
| `linked_neighbor_mags` | Distinct MAGs assigned to directly linked left/right neighbor segments. | Lists immediate MAG candidates. |
| `linked_neighbor_mag_count` | Number of `linked_neighbor_mags`. | Quantifies immediate MAG ambiguity. |
| `multi_mag_ambiguity` | Component-level flag: multiple MAGs occur or a component segment has multiple MAG assignments. | Warns that wider graph context is not uniquely attributable. |
| `left_neighbors_ge_1kb` | Unique direct neighbors at the parent’s left graph end that are at least 1 kb. | Describes end-specific context. |
| `left_viral_neighbors_ge_1kb` | Left eligible neighbors classified as viral. | Describes left viral context. |
| `left_mag_neighbors_ge_1kb` | Left eligible neighbors associated with a MAG. | Describes left MAG context. |
| `left_unclassified_neighbors_ge_1kb` | Left eligible neighbors neither viral nor MAG-associated. | Describes unresolved left context. |
| `right_neighbors_ge_1kb` | Unique direct neighbors at the parent’s right graph end that are at least 1 kb. | Describes end-specific context. |
| `right_viral_neighbors_ge_1kb` | Right eligible neighbors classified as viral. | Describes right viral context. |
| `right_mag_neighbors_ge_1kb` | Right eligible neighbors associated with a MAG. | Describes right MAG context. |
| `right_unclassified_neighbors_ge_1kb` | Right eligible neighbors neither viral nor MAG-associated. | Describes unresolved right context. |
| `left_right_same_mag` | `true` if left/right MAG sets intersect, `false` if both exist but do not, otherwise `NA`. | Tests whether both ends support at least one common MAG. |
| `neighbor_deepest_shared_taxonomic_rank` | Deepest common GTDB prefix among any left-MAG/right-MAG pair. | Reports the finest cross-end taxonomic agreement. |
| `neighbor_deepest_shared_taxon` | Taxon at that shared rank. | Names the cross-end agreement. |
| `neighbor_taxonomy_ambiguous` | Whether more than one distinct MAG occurs across the two immediate-neighbor sets. | Separates taxonomic agreement from unique MAG support. |
| `component_majority_taxonomic_rank_50pct` | Component majority rank copied from the component report. | Provides broader context beside immediate neighbors. |
| `component_majority_taxon_50pct` | Component majority taxon. | Names the broader majority lineage. |
| `component_majority_taxon_bp_proportion_ge_1kb` | Fraction of eligible component bp supporting that taxon. | Quantifies broader support. |

Left/right follow the oriented GFA link record: for a `+` occurrence, exit is
right and entry is left; these ends reverse for `-`. If duplicate records place
the same neighbor at both ends, it contributes to both end-specific sets.

## `all_gfa_virus_vs_virus.tsv`

Produced by `gfa_virus_vs_virus`, this report contains every unordered pair of
viral calls whose parent segments occur in the same connected component. The
selected route minimizes the number of GFA edges, not sequence length. The
lexicographically deterministic route is reported when several shortest routes
exist, together with the number of equally short routes.

| Column | Calculation | Purpose |
|---|---|---|
| `sample` | Source assembly/sample identifier. | Links the pair to its GFA. |
| `component_id` | Shared connected-component label. | Joins the pair to component statistics. |
| `votu1` | Lexically first viral-call ID in the pair. | First pair member. |
| `votu1_parent_segment` | GFA parent segment of `votu1`. | Identifies its graph node. |
| `votu1_representative` | Viral-cluster representative of `votu1`. | Connects the call to dereplicated analyses. |
| `votu1_is_representative` | Whether `votu1` is itself that representative. | Supports representative-only filtering. |
| `votu1_link_end` | `left`, `right`, or both for the first edge of the selected path; `NA` for the same parent. | Records which end connects toward `votu2`. |
| `votu2` | Lexically second viral-call ID in the pair. | Second pair member. |
| `votu2_parent_segment` | GFA parent segment of `votu2`. | Identifies its graph node. |
| `votu2_representative` | Viral-cluster representative of `votu2`. | Connects the call to dereplicated analyses. |
| `votu2_is_representative` | Whether `votu2` is itself that representative. | Supports representative-only filtering. |
| `votu2_link_end` | End used by the last edge of the selected path; `NA` for the same parent. | Records which end connects toward `votu1`. |
| `same_parent_segment` | Whether both viral calls map to one GFA segment. | Prevents distance zero from being interpreted as a graph link. |
| `shortest_path_edge_count` | Minimum number of non-self GFA edges between parent segments. | Measures graph separation. |
| `equally_short_path_count` | Number of paths having that minimum edge count. | Quantifies route ambiguity. |
| `shortest_path_ambiguous` | Whether `equally_short_path_count` exceeds one. | Flags summaries dependent on an arbitrary canonical route. |
| `canonical_path_segments` | Semicolon-separated segments on the deterministic selected shortest path, including endpoints. | Makes the calculation auditable. |
| `intermediate_segment_count` | Path segments excluding both viral endpoints. | Counts all intervening nodes. |
| `intermediate_bp` | Original GFA bp of all intermediate segments. | Measures intervening sequence without filtering. |
| `intermediate_segments_ge_1kb` | Intermediate segments at least 1 kb. | Filtered intervening-node count. |
| `intermediate_bp_ge_1kb` | Bp in eligible intermediate segments. | Filtered intervening length. |
| `intermediate_viral_segments_ge_1kb` | Eligible intermediate segments classified as viral. | Detects additional viral nodes on the path. |
| `intermediate_viral_bp_ge_1kb` | Bp in those intermediate viral segments. | Quantifies intervening viral sequence. |
| `intermediate_mag_segments_ge_1kb` | Eligible intermediate segments associated with a MAG. | Detects recovered MAG sequence on the path. |
| `intermediate_mag_bp_ge_1kb` | Bp in those intermediate MAG-associated segments. | Quantifies intervening MAG sequence. |
| `intermediate_unclassified_segments_ge_1kb` | Eligible intermediate segments neither viral nor MAG-associated. | Counts unresolved path context. |
| `intermediate_unclassified_bp_ge_1kb` | Bp in those unclassified intermediate segments. | Quantifies unresolved path context. |
| `intermediate_viral_mag_overlap_segments_ge_1kb` | Eligible intermediate segments in both categories. | Makes category overlap explicit. |
| `intermediate_viral_mag_overlap_bp_ge_1kb` | Bp in overlapping intermediate segments. | Explains overlapping category totals. |
| `intermediate_mags` | Distinct MAG IDs represented by eligible intermediate segments. | Lists intervening MAG candidates. |
| `intermediate_mag_count` | Number of `intermediate_mags`. | Quantifies intervening MAG diversity. |
| `multi_mag_ambiguity` | Whether multiple intermediate MAGs occur or an intermediate segment has multiple assignments. | Warns against a unique MAG interpretation of the path. |

For directly adjacent viral parent segments, the path contains one edge and no
intermediate segments. Viral calls on the same parent have distance zero and
`same_parent_segment=true`. Missing parent segments remain visible in the
per-virus report but cannot be assigned a component or included in a pair.

All graph associations are assembly evidence. Repeats, strain mixtures,
misassemblies, binning errors, and shared sequence can generate links; none of
the reports alone establishes viral circularity, integration, or host identity.
