rule gfa_component_vs_virus:
    input:
        gfa=rules.fastg2gfa.output,
        viral_statistics=rules.statistics_viral_dataset.output.statistics,
        mag_directory=rules.collect_all_checkm2_bins.output.bins,
        mag_statistics=rules.statistics_mag_dataset.output.statistics
    output:
        patterns=os.path.join(RESULTS_DIR, "viruses", "gfa_patterns", "{assembly}_gfa_patterns.tsv"),
        linked_votus=os.path.join(RESULTS_DIR, "viruses", "gfa_patterns", "{assembly}_linked_votus.tsv")
    params:
        min_length=1000
    conda:
        os.path.join(ENV_DIR, "viral_dereplication.yaml")
    log:
        os.path.join(RESULTS_DIR, "logs", "gfa_patterns", "{assembly}.log")
    message:
        "Summarizing the assembly-graph context of viral representatives in {wildcards.assembly}"
    shell:
        """
        (date && python scripts/gfa_pattern_report.py \
            --gfa {input.gfa:q} \
            --viral-statistics {input.viral_statistics:q} \
            --mag-directory {input.mag_directory:q} \
            --mag-statistics {input.mag_statistics:q} \
            --sample {wildcards.assembly:q} \
            --min-length {params.min_length} \
            --output {output.patterns:q} \
            --links-output {output.linked_votus:q} && date) &> {log:q}
        """

rule gfa_virus_vs_virus:
    input:
        patterns=expand(
            os.path.join(RESULTS_DIR, "viruses", "gfa_patterns", "{assembly}_gfa_patterns.tsv"),
            assembly=SAMPLES_VIR,
        ),
        linked_votus=expand(
            os.path.join(RESULTS_DIR, "viruses", "gfa_patterns", "{assembly}_linked_votus.tsv"),
            assembly=SAMPLES_VIR,
        )
    output:
        patterns=os.path.join(RESULTS_DIR, "viruses", "gfa_patterns", "all_viral_gfa_patterns.tsv"),
        linked_votus=os.path.join(RESULTS_DIR, "viruses", "gfa_patterns", "all_linked_votus.tsv")
    log:
        os.path.join(RESULTS_DIR, "logs", "gfa_patterns", "combine.log")
    message:
        "Combining viral assembly-graph reports"
    shell:
        """
        (date &&
        patterns_tmp={output.patterns:q}.tmp &&
        links_tmp={output.linked_votus:q}.tmp &&
        awk 'FNR == 1 && NR != 1 {{next}} {{print}}' {input.patterns:q} > "$patterns_tmp" &&
        awk 'FNR == 1 && NR != 1 {{next}} {{print}}' {input.linked_votus:q} > "$links_tmp" &&
        mv "$patterns_tmp" {output.patterns:q} &&
        mv "$links_tmp" {output.linked_votus:q} &&
        date) &> {log:q}
        """

# Checking similarities between viruses kept in case for instance some viruses are included in others
rule blast_dereplicated_viruses:
    output:
        blast_results = os.path.join(RESULTS_DIR, "viruses", "final_set_virus", "blastn_dereplicated_viruses_vs_all.tsv"),
    input: 
        fna_viruses_derep = rules.all_combined_viruses.output
    conda: os.path.join(ENV_DIR, "viral_dereplication.yaml")
    threads: config['blast']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "blast_between_dereplicated_viruses.log")
    message: "Checking similarities of dereplicated viruses"
    shell:
        """(date && blastn -num_threads {threads} -query {input.fna_viruses_derep} -subject {input.fna_viruses_derep} -outfmt '6 std qlen slen' -max_target_seqs 10000 -out {output.blast_results} && date) > {log}"""
