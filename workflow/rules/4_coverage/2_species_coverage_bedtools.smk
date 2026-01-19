# Estimation of the covered fraction for each virus
rule bedtools_genomecov:
    output: os.path.join(RESULTS_DIR, "{kingdom}", "minimap2", "bedtools_for_{sample}_from_{completeness}_{kingdom}.tsv")
    input: rules.filter_mappings_for_coverage.output
    conda: os.path.join(ENV_DIR, "coverage.yaml")
    threads: config['bedtools']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "{sample}_bedtools_for_coverage_{completeness}_{kingdom}.log")
    message: "Running bedtools genomecov"
    shell:
        """(date && bedtools genomecov -max 1 -ibam {input} | awk '$2=="1"' | awk '$1!="genome"' | sed 's/^/{wildcards.sample}\t/g' > {output} && date) &> {log}"""

rule final_coverage_bedtools:
    output:
        filename=os.path.join(RESULTS_DIR, "{kingdom}", "coverm", "bedtools_filtered_coverm_{method}_for_{completeness}_{kingdom}.tsv")
    input: 
        coverage=rules.coverm_contig.output,
        presence=expand(os.path.join(RESULTS_DIR, "{{kingdom}}", "minimap2", "bedtools_for_{sample}_from_{{completeness}}_{{kingdom}}.tsv"), sample=SAMPLES),
    threads: config['minimap2']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "coverm_bedtools_{method}_for_{completeness}_{kingdom}.log")
    shell: 
        """(date && python scripts/discarding_absences_from_coverages_bedtools.py {input.coverage} $(echo {input.presence} | cut -d " " -f1) {wildcards.completeness} {wildcards.kingdom} {output.filename} && date) &> {log}"""
