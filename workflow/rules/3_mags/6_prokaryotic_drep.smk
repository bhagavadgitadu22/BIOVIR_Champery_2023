rule dRep_prepare:
    input:
        checkm=rules.collect_all_checkm2_bins.output.quality
    output:
        genome_info=os.path.join(RESULTS_DIR, "bins", "qc", "pre_drep", "drep_genome_info.csv")
    message: "Converting CheckM2 quality scores to dRep genomeInfo format"
    script:
        "../../scripts/pre_drep_to_drep.py"

rule dRep:
    input:
        bins=rules.collect_all_checkm2_bins.output.bins,
        genome_info=rules.dRep_prepare.output.genome_info
    output:
        work=directory(os.path.join(RESULTS_DIR, "bins", "dRep"))
    conda: os.path.join(ENV_DIR, "binning_drep.yaml")
    log:
        os.path.join(RESULTS_DIR, "logs/drep/drep.log")
    params:
        completeness=config["metawrap"]["completeness"],
        contamination=config["metawrap"]["contamination"],
        ani=config["dRep"]["ani"],
        coverage=config["dRep"]["coverage"]
    threads: config["dRep"]["threads"]
    message: "Filtering MAGs by shared quality thresholds and selecting dRep representatives"
    shell:
        """
        (date &&
        dRep dereplicate {output.work} -p {threads} \
            -comp {params.completeness} -con {params.contamination} \
            -sa {params.ani} -nc {params.coverage} \
            -comW 1 -conW 5 -strW 0 -N50W 0.5 -sizeW 0 -centW 0 \
            --genomeInfo {input.genome_info} -g {input.bins}/*.fa &&
        date) &> {log}
        """

rule final_prokaryotic_mag_datasets:
    input:
        drep=rules.dRep.output.work,
        checkm=rules.collect_all_checkm2_bins.output.quality,
        all_bins=rules.collect_all_checkm2_bins.output.bins
    output:
        report=os.path.join(RESULTS_DIR, "bins", "final_mag_dataset", "final_prokaryotic_MAG_report.tsv"),
        representatives=directory(os.path.join(RESULTS_DIR, "bins", "final_mag_dataset", "finalProkaryoticBins"))
    params:
        completeness=config["metawrap"]["completeness"],
        contamination=config["metawrap"]["contamination"]
    message: "Annotating dRep membership and creating the representative dataset"
    shell:
        """python scripts/build_final_mag_datasets.py \
            --domain prokaryotic --qc-report {input.checkm:q} --drep {input.drep:q} --all-bins {input.all_bins:q} \
            --completeness {params.completeness:q} --contamination {params.contamination:q} \
            --final-report {output.report:q} --representatives {output.representatives:q}"""

checkpoint representative_prokaryotic_mag_inventory:
    input:
        bins=rules.final_prokaryotic_mag_datasets.output.representatives
    output:
        inventory=os.path.join(RESULTS_DIR, "bins", "final_mag_dataset", "representative_prokaryotic_MAG_inventory.tsv")
    log: os.path.join(RESULTS_DIR, "logs", "representative_prokaryotic_MAG_inventory.log")
    message: "Validating and inventorying representative MAG FASTAs"
    shell:
        """(date && python scripts/build_mag_inventory.py \
            --bins {input.bins:q} \
            --output {output.inventory:q} && date) &> {log:q}"""
