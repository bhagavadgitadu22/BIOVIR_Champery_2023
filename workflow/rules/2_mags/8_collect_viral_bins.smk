BINNED_VIRAL_DIR = os.path.join(RESULTS_DIR, "viruses", "binned")
BINNED_VIRAL_SCRIPT = srcdir("../../scripts/build_binned_viral_dataset.py")
BINNED_VIRAL_CONFIG = config.get("binned_viruses", {})

rule collect_viral_bins:
    input:
        reports=expand(rules.bin_domain_report_per_assembly.output, assembly=SAMPLES_MAG),
        predictions=expand(rules.deepmicroclass.output, assembly=SAMPLES_MAG),
        genomad=expand(os.path.join(RESULTS_DIR, "viruses/genomad/geNomad_{assembly}.filtered.renamed.contigs/{assembly}.filtered.renamed.contigs_summary/{assembly}.filtered.renamed.contigs_virus_summary.tsv"), assembly=SAMPLES_MAG)
    output:
        bins=directory(os.path.join(BINNED_VIRAL_DIR, "native_bins")),
        report=os.path.join(BINNED_VIRAL_DIR, "selection.tsv")
    params:
        script=BINNED_VIRAL_SCRIPT,
        fraction=BINNED_VIRAL_CONFIG.get("min_viral_fraction", 0.5)
    conda: os.path.join(ENV_DIR, "viral_dereplication.yaml")
    log: os.path.join(RESULTS_DIR, "logs/binned_viruses/collect.log")
    shell:
        """python {params.script:q} collect --reports {input.reports:q} --predictions {input.predictions:q} \
            --genomad-reports {input.genomad:q} --min-viral-fraction {params.fraction} \
            --bins {output.bins:q} --report {output.report:q} > {log:q} 2>&1"""

rule merge_viral_bins:
    input:
        report=rules.collect_viral_bins.output.report,
        bins=rules.collect_viral_bins.output.bins
    output:
        bins=directory(os.path.join(BINNED_VIRAL_DIR, "joined_bins")),
        fasta=os.path.join(BINNED_VIRAL_DIR, "all_binned_viruses.fna"),
        inventory=os.path.join(BINNED_VIRAL_DIR, "inventory.tsv"),
        layout=os.path.join(BINNED_VIRAL_DIR, "contig_coordinates.tsv")
    params:
        script=BINNED_VIRAL_SCRIPT,
        separator=BINNED_VIRAL_CONFIG.get("separator_length", 100)
    conda: os.path.join(ENV_DIR, "viral_dereplication.yaml")
    log: os.path.join(RESULTS_DIR, "logs/binned_viruses/merge.log")
    shell:
        """python {params.script:q} merge --report {input.report:q} --bins {output.bins:q} \
            --fasta {output.fasta:q} --inventory {output.inventory:q} --layout {output.layout:q} \
            --separator-length {params.separator} > {log:q} 2>&1"""

rule checkv_binned_viruses:
    input:
        fasta=rules.merge_viral_bins.output.fasta,
        db=config["checkv"]["database"]
    output: os.path.join(BINNED_VIRAL_DIR, "checkv/quality_summary.tsv")
    params: script=BINNED_VIRAL_SCRIPT, work=os.path.join(BINNED_VIRAL_DIR, "checkv")
    threads: config["checkv"]["threads"]
    conda: os.path.join(ENV_DIR, "viral_detection.yaml")
    log: os.path.join(RESULTS_DIR, "logs/binned_viruses/checkv.log")
    shell:
        """python {params.script:q} checkv --fasta {input.fasta:q} --database {input.db:q} \
            --work {params.work:q} --threads {threads} > {log:q} 2>&1"""

rule genomad_binned_viruses:
    input:
        fasta=rules.merge_viral_bins.output.fasta,
        db=config["genomad"]["database"]
    output:
        taxonomy=os.path.join(BINNED_VIRAL_DIR, "genomad_taxonomy.tsv"),
        summary=os.path.join(BINNED_VIRAL_DIR, "genomad_summary.tsv")
    params:
        script=BINNED_VIRAL_SCRIPT,
        database=os.path.dirname(config["genomad"]["database"]),
        work=os.path.join(BINNED_VIRAL_DIR, "genomad")
    threads: config["genomad"]["threads"]
    conda: os.path.join(ENV_DIR, "viral_taxonomy.yaml")
    log: os.path.join(RESULTS_DIR, "logs/binned_viruses/genomad.log")
    shell:
        """python {params.script:q} genomad --fasta {input.fasta:q} --database {params.database:q} \
            --work {params.work:q} --threads {threads} --taxonomy {output.taxonomy:q} \
            --summary {output.summary:q} > {log:q} 2>&1"""

rule cluster_binned_viruses:
    input:
        fasta=rules.merge_viral_bins.output.fasta,
        checkv=rules.checkv_binned_viruses.output
    output:
        blast=os.path.join(BINNED_VIRAL_DIR, "clustering/blast.tsv"),
        ani=os.path.join(BINNED_VIRAL_DIR, "clustering/ani.tsv"),
        clusters=os.path.join(BINNED_VIRAL_DIR, "clustering/clusters.tsv"),
        representatives=os.path.join(BINNED_VIRAL_DIR, "representatives.fna"),
        names=os.path.join(BINNED_VIRAL_DIR, "representative_names.txt")
    params:
        script=BINNED_VIRAL_SCRIPT,
        ani=BINNED_VIRAL_CONFIG.get("min_ani", 95),
        tcov=BINNED_VIRAL_CONFIG.get("min_tcov", 85),
        qcov=BINNED_VIRAL_CONFIG.get("min_qcov", 0)
    threads: config["blast"]["threads"]
    conda: os.path.join(ENV_DIR, "viral_dereplication.yaml")
    log: os.path.join(RESULTS_DIR, "logs/binned_viruses/clustering.log")
    shell:
        """python {params.script:q} cluster --fasta {input.fasta:q} --checkv {input.checkv:q} \
            --blast {output.blast:q} --ani {output.ani:q} --clusters {output.clusters:q} \
            --representatives {output.representatives:q} --names {output.names:q} --threads {threads} \
            --min-ani {params.ani} --min-tcov {params.tcov} --min-qcov {params.qcov} > {log:q} 2>&1"""

rule statistics_binned_viral_dataset:
    input:
        report=rules.collect_viral_bins.output.report,
        inventory=rules.merge_viral_bins.output.inventory,
        checkv=rules.checkv_binned_viruses.output,
        taxonomy=rules.genomad_binned_viruses.output.taxonomy,
        summary=rules.genomad_binned_viruses.output.summary,
        clusters=rules.cluster_binned_viruses.output.clusters
    output: statistics=os.path.join(BINNED_VIRAL_DIR, "statistics_binned_viral_dataset.tsv")
    params: script=BINNED_VIRAL_SCRIPT
    conda: os.path.join(ENV_DIR, "viral_dereplication.yaml")
    log: os.path.join(RESULTS_DIR, "logs/binned_viruses/statistics.log")
    shell:
        """python {params.script:q} statistics --report {input.report:q} --inventory {input.inventory:q} \
            --checkv {input.checkv:q} --taxonomy {input.taxonomy:q} --summary {input.summary:q} \
            --clusters {input.clusters:q} --output {output.statistics:q} > {log:q} 2>&1"""
