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
        "seqtk subseq {input.genes} {input.ids} | seqkit rmdup -n - > {output.fna}"

# Mapping to extracted genes
rule minimap2_marker_mapping:
    input:
        ref=rules.extract_sequences_marker.output.fna,
        read1=os.path.join(RESULTS_DIR, "cutadapt", "{assembly}_R1_cutadapt.fastq.gz"),
        read2=os.path.join(RESULTS_DIR, "cutadapt", "{assembly}_R2_cutadapt.fastq.gz"),
    output:
        bam=os.path.join(RESULTS_DIR, "uscg", "minimap2", "minimap2_{assembly}_mapped_on_uscg.bam"),
        bai=os.path.join(RESULTS_DIR, "uscg", "minimap2", "minimap2_{assembly}_mapped_on_uscg.bam.bai")
    threads: config['minimap2']['threads']
    params:
        reference_bases_dealt_at_once = "16G"
    conda: os.path.join(ENV_DIR, "coverage.yaml")
    log: os.path.join(RESULTS_DIR, "logs/mapping/{assembly}_on_uscg.log")
    shell:
        """(date && 
        minimap2 -ax sr --secondary=no -I {params.reference_bases_dealt_at_once} -t {threads} {input.ref:q} {input.read1:q} {input.read2:q} | \
        samtools sort -@ {threads} -o {output.bam:q} &&
        samtools index -@ {threads} -o {output.bai:q} {output.bam:q} &&
        date) &> {log}"""

# Calculate coverage of marker genes
# First reads
rule coverm_filter_marker:
    input:
        bam=rules.minimap2_marker_mapping.output.bam,
        bai=rules.minimap2_marker_mapping.output.bai
    output:
        out=os.path.join(RESULTS_DIR, "uscg", "minimap2", "minimap2_{assembly}_mapped_on_uscg_filtered.bam")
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

# Then count abundance of each gene (trimmed-mean coverage)
rule coverm_count_marker:
    input:
        bam=os.path.join(RESULTS_DIR, "uscg", "minimap2", "minimap2_{assembly}_mapped_on_uscg_filtered.bam")
    output:
        out=os.path.join(RESULTS_DIR, "uscg", "coverm", "uscg_coverm_trimmed_mean_{assembly}.out")
    conda: os.path.join(ENV_DIR, "coverage.yaml")
    threads: config['coverm']['threads']
    shell:
        "coverm contig -t {threads} -b {input.bam:q} -m trimmed_mean -o {output.out:q}"

# Calculate counts per sample
# For each of the 15 USCG, summing the trimmed-mean coverage of all gene hits in the sample
# For 5 of them eukaryotic and prokaryotic versions are summed together
rule counts_per_category_uscg:
    input:
        hits=rules.select_best_uscg_hits.output.hits,
        coverm=rules.coverm_count_marker.output.out
    output:
        counts=os.path.join(RESULTS_DIR, "uscg", "counts", "counts_per_category_uscg_{assembly}.tsv")
    shell:
        "python scripts/summarize_uscg_categories.py --hits {input.hits:q} --coverage {input.coverm:q} --output {output.counts:q}"

# Summarize statistics across samples
# One row per sample with the maximal, mean and median coverage among the 15 USCG categories
# Quality control: 
# - Observed_marker_categories: how many of the 15 categories were detected
# - Duplicated_marker_categories counts categories where more than one predicted gene was assigned to that category
rule summary_stats_uscg:
    input:
        counts=expand(os.path.join(RESULTS_DIR, "uscg", "counts", "counts_per_category_uscg_{assembly}.tsv"), assembly=SAMPLES)
    output:
        summary=os.path.join(RESULTS_DIR, "uscg_abundance_per_sample.tsv")
    log: os.path.join(RESULTS_DIR, "logs", "summary_stats_uscg.log")
    shell:
        """(date &&
        python scripts/summarize_uscg_abundance.py --output {output.summary:q} {input.counts:q} &&
        date) &> {log:q}"""
