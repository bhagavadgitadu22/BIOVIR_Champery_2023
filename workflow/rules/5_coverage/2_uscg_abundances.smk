# Protein prediction
rule pyrodigal:
    input:
        fa=rules.filter_length_1000.output
    output:
        proteins=os.path.join(RESULTS_DIR, "proteins", "proteins_{assembly}.faa"),
        genes=os.path.join(RESULTS_DIR, "proteins", "genes_{assembly}.fna")
    conda: os.path.join(ENV_DIR, "uscg.yaml")
    threads: config['pyrodigal']['threads']
    shell:
        "pyrodigal -j {threads} -i {input.fa} -a {output.proteins} -d {output.genes} -p meta"

# HMM search for USCGs
rule hmmsearch_uscg:
    input:
        proteins=rules.pyrodigal.output.proteins,
        uscg="../data/all_USCG.hmm"
    output:
        tbl=os.path.join(RESULTS_DIR, "uscg", "hmm", "uscg_hits_{assembly}.tbl"),
        txt=os.path.join(RESULTS_DIR, "uscg", "hmm", "uscg_hmmsearch_{assembly}.txt")
    conda: os.path.join(ENV_DIR, "uscg.yaml")
    threads: config['hmmsearch']['threads']
    shell:
        "hmmsearch --cut_ga --cpu {threads} --tblout {output.tbl} {input.uscg} {input.proteins} > {output.txt}"

# Extracting sequences of identified marker genes
# looking for highest hit score (and lowest e-value in case of ties) for each gene
rule select_best_uscg_hits:
    input:
        tbl=rules.hmmsearch_uscg.output.tbl
    output:
        hits=os.path.join(RESULTS_DIR, "uscg", "hmm", "best_uscg_hits_{assembly}.tsv")
    shell:
        "python scripts/select_best_uscg_hits.py --tblout {input.tbl:q} --output {output.hits:q}"

rule extract_ids_uscg:
    input:
        hits=rules.select_best_uscg_hits.output.hits
    output:
        ids=os.path.join(RESULTS_DIR, "uscg", "hmm", "uscg_hits_{assembly}_ids.txt")
    shell:
        "tail -n +2 {input.hits:q} | cut -f1 > {output.ids:q}"

rule extract_sequences_marker:
    input:
        genes=rules.pyrodigal.output.genes,
        ids=rules.extract_ids_uscg.output.ids
    output:
        fna=os.path.join(RESULTS_DIR, "uscg", "hmm", "uscg_genes_{assembly}.fna")
    conda: os.path.join(ENV_DIR, "uscg.yaml")
    shell:
        """
        if [ -s {input.ids:q} ]; then
            seqtk subseq {input.genes:q} {input.ids:q} > {output.fna:q}
        else
            : > {output.fna:q}
        fi
        """

# One reference shared by every sample, including samples with no assembled markers.
checkpoint build_uscg_catalog:
    input:
        hits=expand(os.path.join(RESULTS_DIR, "uscg", "hmm", "best_uscg_hits_{assembly}.tsv"), assembly=SAMPLES),
        sequences=expand(os.path.join(RESULTS_DIR, "uscg", "hmm", "uscg_genes_{assembly}.fna"), assembly=SAMPLES)
    output:
        fasta=os.path.join(RESULTS_DIR, "uscg", "joint", "catalog.fna"),
        metadata=os.path.join(RESULTS_DIR, "uscg", "joint", "catalog.tsv")
    params:
        samples=SAMPLES
    conda: os.path.join(ENV_DIR, "uscg.yaml")
    log: os.path.join(RESULTS_DIR, "logs", "build_uscg_catalog.log")
    shell:
        "python scripts/build_uscg_catalog.py --samples {params.samples:q} --hits {input.hits:q} --sequences {input.sequences:q} --output {output.fasta:q} --metadata {output.metadata:q} > {log:q} 2>&1"

rule index_uscg_catalog:
    input:
        ref=rules.build_uscg_catalog.output.fasta
    output:
        index=os.path.join(RESULTS_DIR, "uscg", "joint", "catalog.mmi")
    conda: os.path.join(ENV_DIR, "coverage.yaml")
    threads: config['minimap2']['threads']
    shell:
        """
        test -s {input.ref:q}
        # FASTA bytes exceed nucleotide count, keeping all targets in one competitive index.
        uscg_index_bases=$(wc -c < {input.ref:q})
        minimap2 -x sr -I "$uscg_index_bases" -t {threads} -d {output.index:q} {input.ref:q}
        """

rule minimap2_marker_mapping:
    input:
        ref=rules.index_uscg_catalog.output.index,
        read1=os.path.join(RESULTS_DIR, "cutadapt", "{assembly}_R1_cutadapt.fastq.gz"),
        read2=os.path.join(RESULTS_DIR, "cutadapt", "{assembly}_R2_cutadapt.fastq.gz")
    output:
        bam=os.path.join(RESULTS_DIR, "uscg", "joint", "minimap2", "minimap2_{assembly}_mapped_on_uscg.bam"),
        bai=os.path.join(RESULTS_DIR, "uscg", "joint", "minimap2", "minimap2_{assembly}_mapped_on_uscg.bam.bai")
    threads: config['minimap2']['threads']
    conda: os.path.join(ENV_DIR, "coverage.yaml")
    log: os.path.join(RESULTS_DIR, "logs/mapping/{assembly}_on_joint_uscg.log")
    shell:
        """(date &&
        minimap2 -ax sr --secondary=no -t {threads} {input.ref:q} {input.read1:q} {input.read2:q} | \
        samtools view -u -F 2308 - | \
        samtools sort -@ {threads} -o {output.bam:q} &&
        samtools index -@ {threads} -o {output.bai:q} {output.bam:q} &&
        date) &> {log:q}"""

# Calculate coverage of marker genes
# First reads
rule coverm_filter_marker:
    input:
        bam=rules.minimap2_marker_mapping.output.bam,
        bai=rules.minimap2_marker_mapping.output.bai
    output:
        out=os.path.join(RESULTS_DIR, "uscg", "joint", "minimap2", "minimap2_{assembly}_mapped_on_uscg_filtered.bam")
    params:
        min_read_identity=config['coverm']['min_read_identity'],
        min_read_coverage=config['coverm']['min_read_coverage']
    conda: os.path.join(ENV_DIR, "coverage.yaml")
    threads: config['coverm']['threads']
    shell:
        """
        coverm filter -t {threads} -b {input.bam:q} -o {output.out:q} \
            --min-read-percent-identity {params.min_read_identity} --min-read-aligned-percent {params.min_read_coverage}
        """

# Mean depth is additive across variants; retain read counts and breadth for QC.
rule coverm_count_marker:
    input:
        bam=os.path.join(RESULTS_DIR, "uscg", "joint", "minimap2", "minimap2_{assembly}_mapped_on_uscg_filtered.bam")
    output:
        out=os.path.join(RESULTS_DIR, "uscg", "joint", "coverm", "uscg_coverm_{assembly}.out")
    conda: os.path.join(ENV_DIR, "coverage.yaml")
    threads: config['coverm']['threads']
    shell:
        "coverm contig -t {threads} -b {input.bam:q} -m mean count covered_fraction --contig-end-exclusion 0 --min-covered-fraction 0 -o {output.out:q}"

# Validate the pooled reference before scheduling sample mapping.
def uscg_category_coverage(wildcards):
    catalog = checkpoints.build_uscg_catalog.get().output.fasta
    if os.path.getsize(catalog) == 0:
        raise ValueError("No USCG markers found in any sample; the joint catalog is empty")
    return os.path.join(RESULTS_DIR, "uscg", "joint", "coverm", f"uscg_coverm_{wildcards.assembly}.out")

rule counts_per_category_uscg:
    input:
        hits=rules.build_uscg_catalog.output.metadata,
        coverm=uscg_category_coverage
    output:
        counts=os.path.join(RESULTS_DIR, "uscg", "joint", "counts", "counts_per_category_uscg_{assembly}.tsv")
    shell:
        "python scripts/summarize_uscg_categories.py --hits {input.hits:q} --output {output.counts:q} --coverage {input.coverm:q}"

# Summarize statistics across samples
# One row per sample with the maximal, mean and median coverage among the 15 USCG categories
# Quality control: 
# - Observed_marker_categories: how many of the 15 categories were detected
# - Multiple_reference_marker_categories counts categories with coverage on several variants
# - Mapped_marker_reads counts read alignments (paired ends counted separately)
# - Catalog_breadth is the length-weighted fraction of the joint catalog covered
rule summary_stats_uscg:
    input:
        counts=expand(os.path.join(RESULTS_DIR, "uscg", "joint", "counts", "counts_per_category_uscg_{assembly}.tsv"), assembly=SAMPLES)
    output:
        summary=os.path.join(RESULTS_DIR, "uscg_abundance_per_sample.tsv")
    log: os.path.join(RESULTS_DIR, "logs", "summary_stats_uscg.log")
    shell:
        """(date &&
        python scripts/summarize_uscg_abundance.py --output {output.summary:q} {input.counts:q} &&
        date) &> {log:q}"""
