# Classify all refined MAGs independently of dRep; join taxonomy in the reports.
rule gtdbtk_pre_drep:
    input:
        bins=rules.collect_all_checkm2_bins.output.bins,
        db=config["gtdbtk"]["database"]
    output:
        bac=os.path.join(RESULTS_DIR, "bins/qc/pre_drep/gtdbtk/classify/gtdbtk.bac120.summary.tsv"),
        arc=os.path.join(RESULTS_DIR, "bins/qc/pre_drep/gtdbtk/classify/gtdbtk.ar53.summary.tsv")
    log: os.path.join(RESULTS_DIR, "logs/gtdbtk_pre_drep.log")
    conda: os.path.join(ENV_DIR, "binning_gtdbtk.yaml")
    threads: config["gtdbtk"]["threads"]
    message: "Assigning GTDB-Tk taxonomy to all refined MAGs"
    shell:
        """
        (date && export GTDBTK_DATA_PATH={input.db} &&
        gtdbtk classify_wf --cpus {threads} -x fa --genome_dir {input.bins} \
            --out_dir $(dirname $(dirname {output.bac})) \
            --mash_db $(dirname $(dirname {output.bac})) &&
        date) &> {log}
        """

rule pre_drep_report:
    input:
        checkm=rules.collect_all_checkm2_bins.output.quality,
        bac=rules.gtdbtk_pre_drep.output.bac,
        arc=rules.gtdbtk_pre_drep.output.arc,
        all_bins=rules.collect_all_checkm2_bins.output.bins
    output:
        report=os.path.join(RESULTS_DIR, "bins/qc/pre_drep/MAG_report.tsv")
    params:
        completeness=config["metawrap"]["completeness"],
        contamination=config["metawrap"]["contamination"]
    message: "Building the annotated report for all MAGs supplied to dRep"
    script:
        "../../scripts/build_pre_drep_report.py"
