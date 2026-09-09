rule normalise_abundance_by_uscg:
    output: os.path.join(RESULTS_DIR, "{kingdom}", "thebigbam", "thebigbam_trimmed_mean_coverage_for_{kingdom}_normalised_by_USCG.tsv")
    input:
        abundance = rules.thebigbam_export.output,
        uscg = rules.summary_stats_uscg.output.summary
    params:
        statistic="MeanUSCG"
    log: os.path.join(RESULTS_DIR, "logs", "normalise_abundance_by_uscg_for_{kingdom}.log")
    message: "Normalising {wildcards.kingdom} abundance by sample-specific USCG abundance"
    shell:
        """(date &&
        python scripts/abundance_normalisation.py \
            --abundance {input.abundance:q} --uscg {input.uscg:q} \
            --statistic {params.statistic:q} --output {output:q} &&
        date) &> {log:q}"""
