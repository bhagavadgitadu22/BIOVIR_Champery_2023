rule checkm2:
    output:
        tsv=os.path.join(RESULTS_DIR, "bins/{assembly}/checkm2/quality_report.tsv")
    input:
        bins=rules.metawrap_refinement.output.bins
    params:
        checkm2_db=config["checkm2"]["database"],
        ext=config["checkm2"]["extension"]
    conda:
        os.path.join(ENV_DIR, "binning_drep.yaml")
    log:
        out=os.path.join(RESULTS_DIR, "logs/checkm2/{assembly}.out.log"),
        err=os.path.join(RESULTS_DIR, "logs/checkm2/{assembly}.err.log")
    threads:
        config["checkm2"]["threads"]
    message:
        "Scoring MetaWRAP-refined bins with CheckM2"
    shell:
        """
        (date &&
        export CHECKM2DB={params.checkm2_db} &&
        checkm2 predict --threads {threads} -x {params.ext} --input {input.bins} --output-directory $(dirname {output.tsv}) --force &&
        date) 2> {log.err} > {log.out}
        """

# gathers every MetaWRAP-refined MAG without applying quality filters
rule collect_all_checkm2_bins:
    output:
        bins=directory(os.path.join(RESULTS_DIR, "bins/qc/pre_drep/all_mags")),
        quality=os.path.join(RESULTS_DIR, "bins/qc/pre_drep/checkm2_all.tsv")
    input:
        reports=expand(os.path.join(RESULTS_DIR, "bins/{assembly}/checkm2/quality_report.tsv"), assembly=SAMPLES_MAG),
        bins=expand(os.path.join(RESULTS_DIR, "bins/{assembly}/metawrap"), assembly=SAMPLES_MAG)
    params:
        assemblies=SAMPLES_MAG
    message:
        "Collecting all refined MAGs and CheckM2 scores with unique names"
    script:
        "../../scripts/collect_all_checkm2_bins.py"
