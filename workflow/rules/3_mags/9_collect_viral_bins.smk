rule collect_viral_bins:
    input:
        reports=expand(rules.bin_domain_report_per_assembly.output, assembly=SAMPLES_MAG),
        predictions=expand(rules.deepmicroclass.output, assembly=SAMPLES_MAG),
        genomad=expand(os.path.join(RESULTS_DIR, "viruses/genomad/geNomad_{assembly}.filtered.renamed.contigs/{assembly}.filtered.renamed.contigs_summary/{assembly}.filtered.renamed.contigs_virus_summary.tsv"), assembly=SAMPLES_MAG)
    output:
        bins=directory(os.path.join(RESULTS_DIR, "viruses", "binned", "native_bins")),
        report=os.path.join(RESULTS_DIR, "viruses", "binned", "selection.tsv")
    params:
        fraction=config["binned_viruses"]["min_viral_fraction"]
    conda: os.path.join(ENV_DIR, "viral_dereplication.yaml")
    log: os.path.join(RESULTS_DIR, "logs/binned_viruses/collect.log")
    shell:
        """python scripts/collect_viral_bins.py --reports {input.reports:q} --predictions {input.predictions:q} \
            --genomad-reports {input.genomad:q} --min-viral-fraction {params.fraction} \
            --bins {output.bins:q} --report {output.report:q} > {log:q} 2>&1"""

rule merge_viral_bins:
    input:
        report=rules.collect_viral_bins.output.report,
        bins=rules.collect_viral_bins.output.bins
    output:
        bins=directory(os.path.join(RESULTS_DIR, "viruses", "binned", "joined_bins")),
        fasta=os.path.join(RESULTS_DIR, "viruses", "binned", "all_binned_viruses.fna"),
        inventory=os.path.join(RESULTS_DIR, "viruses", "binned", "inventory.tsv"),
        layout=os.path.join(RESULTS_DIR, "viruses", "binned", "contig_coordinates.tsv")
    params:
        separator=config["binned_viruses"]["separator_length"]
    conda: os.path.join(ENV_DIR, "viral_dereplication.yaml")
    log: os.path.join(RESULTS_DIR, "logs/binned_viruses/merge.log")
    shell:
        """python scripts/merge_viral_bins.py --report {input.report:q} --bins {output.bins:q} \
            --fasta {output.fasta:q} --inventory {output.inventory:q} --layout {output.layout:q} \
            --separator-length {params.separator} > {log:q} 2>&1"""

rule checkv_binned_viruses:
    input:
        fasta=rules.merge_viral_bins.output.fasta,
        db=config["checkv"]["database"]
    output: os.path.join(RESULTS_DIR, "viruses", "binned", "checkv/quality_summary.tsv")
    threads: config["checkv"]["threads"]
    conda: os.path.join(ENV_DIR, "viral_detection.yaml")
    log: os.path.join(RESULTS_DIR, "logs/binned_viruses/checkv.log")
    shell:
        """(date && checkv end_to_end -t {threads} -d {input.db} {input.fasta} $(dirname {output}) && date) &> {log}"""

rule genomad_binned_viruses:
    input:
        fasta=rules.merge_viral_bins.output.fasta,
        db=config["genomad"]["database"]
    output:
        taxonomy=os.path.join(RESULTS_DIR, "viruses", "binned", "genomad", "all_binned_viruses_annotate", "all_binned_viruses_taxonomy.tsv"),
        summary=os.path.join(RESULTS_DIR, "viruses", "binned", "genomad", "all_binned_viruses_summary", "all_binned_viruses_virus_summary.tsv")
    threads: config["genomad_binned_viruses"]["threads"]
    conda: os.path.join(ENV_DIR, "viral_taxonomy.yaml")
    log: os.path.join(RESULTS_DIR, "logs/binned_viruses/genomad.log")
    shell:
        """(date && genomad end-to-end --disable-find-proviruses --threads {threads} --enable-score-calibration --composition virome --max-fdr 0.05 {input.fasta} $(dirname $(dirname {output.taxonomy})) $(dirname {input.db}) && date) &> {log}"""

# Dereplication of the viruses
rule blast_before_dereplication_binned_viruses:
    input:
        fna_viruses_not_derep = rules.merge_viral_bins.output.fasta
    output: 
        blast_results = os.path.join(RESULTS_DIR, "viruses", "binned", "blastn_all_viruses_not_dereplicated.tsv")
    conda: os.path.join(ENV_DIR, "viral_dereplication.yaml")
    threads: config['blast_binned_viruses']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "binned_viruses", "blast.log")
    message: "BLAST all-vs-all of the viruses"
    shell:
        """
        (date && 
        blastn -num_threads {threads} -query {input.fna_viruses_not_derep} -subject {input.fna_viruses_not_derep} \
            -outfmt '6 std qlen slen' -max_target_seqs 10000 -out {output.blast_results} &&
        date) &> {log}
        """

rule ani_for_dereplication_binned_viruses:
    input:
        blast_results = rules.blast_before_dereplication_binned_viruses.output.blast_results, 
        fna_viruses_not_derep = rules.merge_viral_bins.output.fasta,
        checkv = rules.checkv_binned_viruses.output
    output: 
        ani_results = os.path.join(RESULTS_DIR, "viruses", "binned", "ani_all_viruses_not_dereplicated.tsv"),
        clustering_results = os.path.join(RESULTS_DIR, "viruses", "binned", "clusters_all_viruses_not_dereplicated.tsv"),
    conda: os.path.join(ENV_DIR, "viral_dereplication.yaml")
    log: os.path.join(RESULTS_DIR, "logs", "binned_viruses", "ani.log")
    message: "ANI for dereplication of the viral dataset"
    shell:
        """
        (date && python scripts/ani_calc.py -i {input.blast_results} -o {output.ani_results} &&
        python scripts/ani_clust.py --fna {input.fna_viruses_not_derep} --ani {output.ani_results} --checkv {input.checkv} \
            --out {output.clustering_results} --min_ani 95 --min_tcov 85 --min_qcov 0 &&
        date) &> {log}
        """

rule viruses_dereplicated_binned_viruses:
    input:
        fna_viruses_not_derep = rules.merge_viral_bins.output.fasta,
        clustering_results = rules.ani_for_dereplication_binned_viruses.output.clustering_results,
    output:
        list_viruses_derep = os.path.join(RESULTS_DIR, "viruses", "binned", "all_viruses_dereplicated.txt"),
        fna_viruses_derep = os.path.join(RESULTS_DIR, "viruses", "binned", "all_viruses_dereplicated.fna"),
    conda: os.path.join(ENV_DIR, "viral_dereplication.yaml")
    log: os.path.join(RESULTS_DIR, "logs", "binned_viruses", "dereplication.log")
    message: "Dereplication of the viral dataset"
    shell:
        """
        (date && cut -f 1 {input.clustering_results} > {output.list_viruses_derep} &&
        seqtk subseq {input.fna_viruses_not_derep} {output.list_viruses_derep} > {output.fna_viruses_derep} && date) &> {log}
        """

rule statistics_binned_viral_dataset:
    input:
        report=rules.collect_viral_bins.output.report,
        inventory=rules.merge_viral_bins.output.inventory,
        checkv=rules.checkv_binned_viruses.output,
        taxonomy=rules.genomad_binned_viruses.output.taxonomy,
        summary=rules.genomad_binned_viruses.output.summary,
        clusters=rules.ani_for_dereplication_binned_viruses.output.clustering_results
    output: statistics=os.path.join(RESULTS_DIR, "viruses", "binned", "statistics_binned_viral_dataset.tsv")
    conda: os.path.join(ENV_DIR, "viral_dereplication.yaml")
    log: os.path.join(RESULTS_DIR, "logs/binned_viruses/statistics.log")
    shell:
        """python scripts/build_binned_viral_statistics.py --report {input.report:q} --inventory {input.inventory:q} \
            --checkv {input.checkv:q} --taxonomy {input.taxonomy:q} --summary {input.summary:q} \
            --clusters {input.clusters:q} --output {output.statistics:q} > {log:q} 2>&1"""
