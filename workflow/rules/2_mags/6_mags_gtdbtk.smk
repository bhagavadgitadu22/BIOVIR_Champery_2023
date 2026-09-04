# GTDB-Tk taxonomy is assigned before dereplication so it can be included in the report describing all MAGs supplied to dRep
rule gtdbtk_pre_drep:
    output:
        bac=os.path.join(RESULTS_DIR, "bins/qc/pre_drep/gtdbtk/classify/gtdbtk.bac120.summary.tsv"),
        arc=os.path.join(RESULTS_DIR, "bins/qc/pre_drep/gtdbtk/classify/gtdbtk.ar53.summary.tsv")
    input:
        bins=rules.collect_all_checkm2_bins.output.bins,
        db="/work/river/Databases/GTDBTk/release232/"
    log:
        os.path.join(RESULTS_DIR, "logs/gtdbtk_pre_drep.log")
    conda:
        os.path.join(ENV_DIR, "binning_gtdbtk.yaml")
    threads:
        config["gtdbtk"]["threads"]
    message:
        "Assigning GTDB-Tk taxonomy to MAGs before dereplication"
    shell:
        """
        (date && export GTDBTK_DATA_PATH={input.db} &&
        gtdbtk classify_wf --cpus {threads} -x fa --genome_dir {input.bins} \
            --out_dir $(dirname $(dirname {output.bac})) \
            --mash_db $(dirname $(dirname {output.bac})) &&
        date) &> {log}
        """

rule pre_drep_report:
    output:
        report=os.path.join(RESULTS_DIR, "bins/qc/pre_drep/MAG_report.tsv")
    input:
        checkm=rules.collect_all_checkm2_bins.output.quality,
        gunc=rules.gunc_run.output.report,
        bac=rules.gtdbtk_pre_drep.output.bac,
        arc=rules.gtdbtk_pre_drep.output.arc,
        all_bins=rules.collect_all_checkm2_bins.output.bins
    params:
        completeness=config["dRep"]["comp"],
        contamination=config["dRep"]["cont"]
    message:
        "Building the annotated report for all MAGs supplied to dRep"
    script:
        "../../scripts/build_pre_drep_report.py"
