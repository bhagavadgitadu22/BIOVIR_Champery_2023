# Inspect raw binner outputs before any MetaWRAP quality selection.
rule bin_domain_report_per_assembly:
    input:
        predictions=rules.deepmicroclass.output,
        gfa=rules.fastg2gfa.output,
        metabat2=os.path.join(RESULTS_DIR, "bins/{assembly}/metabat2"),
        comebin=os.path.join(RESULTS_DIR, "bins/{assembly}/comebin/comebin_res/comebin_res_bins"),
        metacat=os.path.join(RESULTS_DIR, "bins/{assembly}/metacat/bins")
    output:
        os.path.join(RESULTS_DIR, "bins/{assembly}/bin_domain_report.tsv")
    params:
        script=srcdir("../../scripts/build_bin_domain_report.py")
    conda: os.path.join(ENV_DIR, "bin_domain_report.yaml")
    threads: config["bin_domain_report"]["threads"]
    log: os.path.join(RESULTS_DIR, "logs/bin_domain_report/{assembly}.log")
    shell:
        """python {params.script:q} --assembly {wildcards.assembly:q} \
            --gfa {input.gfa:q} --predictions {input.predictions:q} --metabat2 {input.metabat2:q} \
            --comebin {input.comebin:q} --metacat {input.metacat:q} \
            --output {output:q} > {log:q} 2>&1"""

rule bin_domain_report:
    input:
        expand(os.path.join(RESULTS_DIR, "bins/{assembly}/bin_domain_report.tsv"), assembly=SAMPLES_MAG)
    output:
        os.path.join(RESULTS_DIR, "bins/qc/pre_metawrap/characteristics_per_bin_pre_metawrap.tsv")
    message: "Combining length-weighted domain reports for all raw bins"
    shell:
        """awk 'FNR == 1 && NR != 1 {{next}} {{print}}' {input:q} > {output:q}"""
