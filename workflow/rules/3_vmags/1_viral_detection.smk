# Look for viruses only in contigs bigger than 1 kbp
rule genomad:
    input: 
        assembly = rules.filter_length_1000.output,
        db = config["genomad"]["database"]
    output: 
        taxonomy = os.path.join(RESULTS_DIR, "viruses", "genomad", "geNomad_{assembly}.filtered.renamed.contigs", "{assembly}.filtered.renamed.contigs_annotate", "{assembly}.filtered.renamed.contigs_taxonomy.tsv"),
        provirus_taxonomy = os.path.join(RESULTS_DIR, "viruses", "genomad", "geNomad_{assembly}.filtered.renamed.contigs", "{assembly}.filtered.renamed.contigs_find_proviruses", "{assembly}.filtered.renamed.contigs_provirus_taxonomy.tsv"),
        summary = os.path.join(RESULTS_DIR, "viruses", "genomad", "geNomad_{assembly}.filtered.renamed.contigs", "{assembly}.filtered.renamed.contigs_summary", "{assembly}.filtered.renamed.contigs_virus_summary.tsv"),
        fasta = os.path.join(RESULTS_DIR, "viruses", "genomad", "geNomad_{assembly}.filtered.renamed.contigs", "{assembly}.filtered.renamed.contigs_summary", "{assembly}.filtered.renamed.contigs_virus.fna"),
    params:
        virome = lambda wildcards: "virome" if "VG" in wildcards.assembly else "metagenome"
    conda: os.path.join(ENV_DIR, "viral_taxonomy.yaml")
    threads: config['genomad']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "{assembly}_genomad.log")
    message: "Finding extra viruses with geNomad"
    shell:
        "(date && genomad end-to-end --threads {threads} --enable-score-calibration --composition {params.virome} --max-fdr 0.05 {input.assembly} $(dirname $(dirname {output.taxonomy})) $(dirname {input.db}) && date) &> {log}"

# Combined viruses from all samples in one batch
rule all_combined_viruses:
    input: expand(os.path.join(RESULTS_DIR, "viruses", "genomad", "geNomad_{assembly}.filtered.renamed.contigs", "{assembly}.filtered.renamed.contigs_summary", "{assembly}.filtered.renamed.contigs_virus.fna"), assembly=SAMPLES_VIR),
    output: os.path.join(RESULTS_DIR, "viruses", "final_set_virus", "all_viruses.fna"),
    log: os.path.join(RESULTS_DIR, "logs", "combining_all_viral_sequences.log")
    message: "Combining all viral sequences from all samples"
    shell:
        """(date && cat {input} > {output} && date) &> {log}"""
