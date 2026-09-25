# one CheckM2 run per sample, on the MetaWRAP-refined bins
rule checkm2:
    input:
        bins=rules.metawrap_refinement.output.bins
    output:
        tsv=os.path.join(RESULTS_DIR, "bins/{assembly}/checkm2/quality_report.tsv")
    params:
        checkm2_db=config["checkm2"]["database"],
        ext=config["checkm2"]["extension"]
    conda: os.path.join(ENV_DIR, "binning_drep.yaml")
    log:
        out=os.path.join(RESULTS_DIR, "logs/checkm2/{assembly}.out.log"),
        err=os.path.join(RESULTS_DIR, "logs/checkm2/{assembly}.err.log")
    threads: config["checkm2"]["threads"]
    message: "Scoring MetaWRAP-refined bins with CheckM2"
    shell:
        """
        (date &&
        export CHECKM2DB={params.checkm2_db} &&
        checkm2 predict --threads {threads} -x {params.ext} --input {input.bins} --output-directory $(dirname {output.tsv}) --force &&
        date) 2> {log.err} > {log.out}
        """

# Classify all refined MAGs independently of dRep; join taxonomy in the reports.
rule gtdbtk_pre_drep:
    input:
        bins=rules.metawrap_refinement.output.bins
    output:
        bac=os.path.join(RESULTS_DIR, "bins/{assembly}/gtdbtk/classify/gtdbtk.bac120.summary.tsv"),
        arc=os.path.join(RESULTS_DIR, "bins/{assembly}/gtdbtk/classify/gtdbtk.ar53.summary.tsv")
    params:
        gtdbtk_db=config["gtdbtk"]["database"],
        summaries=srcdir("../../scripts/collect_all_gtdbtk_results.py")
    log: os.path.join(RESULTS_DIR, "logs/gtdbtk/{assembly}.log")
    conda: os.path.join(ENV_DIR, "binning_gtdbtk.yaml")
    threads: config["gtdbtk"]["threads"]
    message: "Assigning GTDB-Tk taxonomy to refined MAGs"
    shell:
        """
        (date && export GTDBTK_DATA_PATH={params.gtdbtk_db:q} &&
        gtdbtk classify_wf --cpus {threads} --pplacer_cpus {threads} \
            -x fa --genome_dir {input.bins:q} \
            --out_dir $(dirname $(dirname {output.bac:q})) &&
        python {params.summaries:q} --ensure-summaries {output.bac:q} {output.arc:q} &&
        date) &> {log:q}
        """

# gathers every MetaWRAP-refined MAG without applying quality filters
rule collect_all_checkm2_bins:
    input:
        reports=expand(os.path.join(RESULTS_DIR, "bins/{assembly}/checkm2/quality_report.tsv"), assembly=SAMPLES_MAG),
        bins=expand(rules.metawrap_refinement.output.bins, assembly=SAMPLES_MAG)
    output:
        bins=directory(os.path.join(RESULTS_DIR, "bins/qc/pre_drep/all_mags")),
        quality=os.path.join(RESULTS_DIR, "bins/qc/pre_drep/checkm2_all.tsv")
    params: assemblies=SAMPLES_MAG
    message: "Collecting all refined MAGs and CheckM2 scores with unique names"
    script:
        "../../scripts/collect_all_checkm2_bins.py"

rule collect_all_gtdbtk_results:
    input:
        bac=expand(rules.gtdbtk_pre_drep.output.bac, assembly=SAMPLES_MAG),
        arc=expand(rules.gtdbtk_pre_drep.output.arc, assembly=SAMPLES_MAG)
    output:
        bac=os.path.join(RESULTS_DIR, "bins/qc/pre_drep/gtdbtk/classify/gtdbtk.bac120.summary.tsv"),
        arc=os.path.join(RESULTS_DIR, "bins/qc/pre_drep/gtdbtk/classify/gtdbtk.ar53.summary.tsv")
    params: assemblies=SAMPLES_MAG
    message: "Combining per-assembly GTDB-Tk taxonomy with sample-prefixed MAG names"
    script:
        "../../scripts/collect_all_gtdbtk_results.py"

rule pre_drep_report:
    input:
        checkm=rules.collect_all_checkm2_bins.output.quality,
        bac=rules.collect_all_gtdbtk_results.output.bac,
        arc=rules.collect_all_gtdbtk_results.output.arc,
        all_bins=rules.collect_all_checkm2_bins.output.bins
    output:
        report=os.path.join(RESULTS_DIR, "bins/qc/pre_drep/MAG_report.tsv")
    params:
        completeness=config["metawrap"]["completeness"],
        contamination=config["metawrap"]["contamination"]
    message: "Building the annotated report for all MAGs supplied to dRep"
    script:
        "../../scripts/build_pre_drep_report.py"
