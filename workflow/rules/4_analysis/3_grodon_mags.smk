rule create_r_envt_grodon:
    output: os.path.join(RESULTS_DIR, "grodon_envt.txt")
    params:
        version=config["grodon"]["version"],
        revision=config["grodon"]["revision"]
    conda: os.path.join(ENV_DIR, "grodon.yaml")
    log: os.path.join(RESULTS_DIR, "logs", "grodon_envt.log")
    shell:
        """Rscript scripts/r_envt_grodon.R {params.version:q} {params.revision:q} > {log:q} 2>&1
        touch {output:q}"""

rule grodon_per_mag:
    input:
        envt=rules.create_r_envt_grodon.output,
        ffn=rules.prepare_mag_genes.output.ffn,
        ribosomal=rules.annotate_mag_gff.output.ribosomal,
        mag_report=lambda wc: (rules.final_eukaryotic_mag_dataset.output.report
            if analysis_mag_inventory()[wc.mag]["Genome_type"] == "eukaryotic"
            else rules.final_prokaryotic_mag_datasets.output.report)
    params:
        genome_type=lambda wc: analysis_mag_inventory()[wc.mag]["Genome_type"],
        temperature=str(config["grodon"]["temperature"])
    output: os.path.join(RESULTS_DIR, "bins", "mag_characteristics", "grodon", "{mag}_grodon.csv")
    log: os.path.join(RESULTS_DIR, "logs", "grodon_{mag}.log")
    conda: os.path.join(ENV_DIR, "grodon.yaml")
    shell:
        """Rscript scripts/grodon_script_per_MAG.R {wildcards.mag:q} {input.ffn:q} \
            {input.mag_report:q} {input.ribosomal:q} {params.genome_type:q} \
            {params.temperature:q} {output:q} > {log:q} 2>&1"""

def outputs_grodon(wildcards):
    return expand(rules.grodon_per_mag.output, mag=analysis_mag_ids())

rule global_grodon:
    input: outputs_grodon
    output: os.path.join(RESULTS_DIR, "bins", "mag_characteristics", "grodon", "all_grodon.csv")
    log: os.path.join(RESULTS_DIR, "logs", "grodon_all.log")
    shell:
        """python scripts/collect_grodon.py --inputs {input:q} --output {output:q} > {log:q} 2>&1"""
