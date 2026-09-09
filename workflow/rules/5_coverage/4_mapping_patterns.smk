rule thebigbam_cds_extraction:
    output: os.path.join(RESULTS_DIR, "{kingdom}", "thebigbam", "thebigbam_cds_characs.tsv")
    input: rules.thebigbam_calculate.output.db
    threads: config['thebigbam_mapping']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "thebigbam_extract_cds_characs_for_{kingdom}.log")
    shell:
        """(date && thebigbam analysis cds-annotations --db {input} --output {output} && date) &> {log}"""

rule thebigbam_mapping_patterns:
    output: os.path.join(RESULTS_DIR, "{kingdom}", "thebigbam", "thebigbam_cds_mapping_patterns.tsv")
    input: rules.thebigbam_calculate.output.db
    threads: config['thebigbam_mapping']['threads']
    params: lambda wildcards: "" if "viruses" in wildcards.kingdom else "--view mag"
    log: os.path.join(RESULTS_DIR, "logs", "thebigbam_extract_cds_mapping_patterns_for_{kingdom}.log")
    shell:
        """(date && thebigbam analysis cds-mapping-patterns --db {input} {params} --output {output} && date) &> {log}"""
