rule gfa_reports_per_sample:
    input:
        gfa=rules.fastg2gfa.output,
        viral_statistics=rules.statistics_viral_dataset.output.statistics,
        mag_directory=rules.collect_all_checkm2_bins.output.bins,
        mag_statistics=rules.statistics_mag_dataset.output.statistics
    output:
        components=os.path.join(RESULTS_DIR, "viruses", "gfa_patterns", "{assembly}_gfa_components.tsv"),
        viruses=os.path.join(RESULTS_DIR, "viruses", "gfa_patterns", "{assembly}_gfa_component_vs_virus.tsv"),
        pairs=os.path.join(RESULTS_DIR, "viruses", "gfa_patterns", "{assembly}_gfa_virus_vs_virus.tsv")
    params:
        min_length=1000
    conda:
        os.path.join(ENV_DIR, "viral_dereplication.yaml")
    log:
        os.path.join(RESULTS_DIR, "logs", "gfa_patterns", "{assembly}.log")
    message:
        "Building component, per-vOTU, and vOTU-pair GFA reports for {wildcards.assembly}"
    shell:
        """
        (date && python scripts/gfa_pattern_report.py \
            --gfa {input.gfa:q} \
            --viral-statistics {input.viral_statistics:q} \
            --mag-directory {input.mag_directory:q} \
            --mag-statistics {input.mag_statistics:q} \
            --sample {wildcards.assembly:q} \
            --min-length {params.min_length} \
            --components-output {output.components:q} \
            --viruses-output {output.viruses:q} \
            --pairs-output {output.pairs:q} && date) &> {log:q}
        """


rule gfa_component_characteristics:
    input:
        expand(
            os.path.join(RESULTS_DIR, "viruses", "gfa_patterns", "{assembly}_gfa_components.tsv"),
            assembly=SAMPLES_VIR,
        )
    output:
        os.path.join(RESULTS_DIR, "viruses", "gfa_patterns", "all_gfa_components.tsv")
    script:
        "../../scripts/combine_tsv.py"


rule gfa_component_vs_virus:
    input:
        expand(
            os.path.join(RESULTS_DIR, "viruses", "gfa_patterns", "{assembly}_gfa_component_vs_virus.tsv"),
            assembly=SAMPLES_VIR,
        )
    output:
        os.path.join(RESULTS_DIR, "viruses", "gfa_patterns", "all_gfa_component_vs_virus.tsv")
    script:
        "../../scripts/combine_tsv.py"


rule gfa_virus_vs_virus:
    input:
        expand(
            os.path.join(RESULTS_DIR, "viruses", "gfa_patterns", "{assembly}_gfa_virus_vs_virus.tsv"),
            assembly=SAMPLES_VIR,
        )
    output:
        os.path.join(RESULTS_DIR, "viruses", "gfa_patterns", "all_gfa_virus_vs_virus.tsv")
    script:
        "../../scripts/combine_tsv.py"
