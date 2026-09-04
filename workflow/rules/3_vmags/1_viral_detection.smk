rule all_combined_viruses:
    output: os.path.join(RESULTS_DIR, "viruses", "final_set_virus", "all_viruses.fna"),
    input: expand(os.path.join(RESULTS_DIR, "viruses", "genomad", "geNomad_{sample}.filtered1000.renamed.contigs", "{sample}.filtered.renamed.contigs_summary", "{sample}.filtered.renamed.contigs_virus.fna"), sample=SAMPLES_VIR),
    log: os.path.join(RESULTS_DIR, "logs", "combining_all_viral_sequences.log")
    message: "Combining all viral sequences from all samples and removing duplicates"
    shell:
        """(date && cat {input} > {output} && date) &> {log}"""

# Look for viruses only in contigs bigger than 1 kbp
rule genomad:
    output: 
        taxonomy = os.path.join(RESULTS_DIR, "viruses", "genomad", "geNomad_{assembly}.filtered1000.renamed.contigs", "{assembly}.filtered.renamed.contigs_annotate", "{assembly}.filtered.renamed.contigs_taxonomy.tsv"),
        summary = os.path.join(RESULTS_DIR, "viruses", "genomad", "geNomad_{assembly}.filtered1000.renamed.contigs", "{assembly}.filtered.renamed.contigs_summary", "{assembly}.filtered.renamed.contigs_virus_summary.tsv"),
        fasta = os.path.join(RESULTS_DIR, "viruses", "genomad", "geNomad_{assembly}.filtered1000.renamed.contigs", "{assembly}.filtered.renamed.contigs_summary", "{assembly}.filtered.renamed.contigs_virus.fna"),
    input: 
        assembly = rules.filter_length_1000.output,
        #db = rules.db_genomad.output,
        db = "/work/river/Databases/genomad_db/genomad_marker_metadata.tsv",
    params:
        virome = lambda wildcards: "virome" if "VG" in wildcards.assembly else "metagenome"
    conda: os.path.join(ENV_DIR, "viral_taxonomy.yaml")
    threads: config['genomad']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "{assembly}_genomad.log")
    message: "Finding extra viruses with geNomad"
    shell:
        "(date && genomad end-to-end --threads {threads} --enable-score-calibration --composition {params.virome} --max-fdr 0.05 {input.assembly} $(dirname $(dirname {output})) $(dirname {input.db}) && date) &> {log}"
