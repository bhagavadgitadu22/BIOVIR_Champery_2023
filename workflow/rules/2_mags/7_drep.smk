rule dRep_prepare:
    input:
        report=rules.pre_drep_report.output.report
    output:
        genome_info=os.path.join(RESULTS_DIR, "bins", "qc", "pre_drep", "drep_genome_info.csv")
    message: "Converting all rows of the pre-dRep report to genomeInfo format"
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
        out=os.path.join(RESULTS_DIR, "logs/drep/drep.out.log"),
        err=os.path.join(RESULTS_DIR, "logs/drep/drep.err.log")
    params:
        ani=config["dRep"]["ani"],
        coverage=config["dRep"]["coverage"]
    threads: config["dRep"]["threads"]
    message: "Clustering all MAGs and selecting representatives by intactness score"
    shell:
        """
        (date &&
        dRep dereplicate {output.work} -p {threads} \
            -comp 0 -con 100 \
            -sa {params.ani} -nc {params.coverage} \
            -comW 1 -conW 5 -strW 0 -N50W 0.5 -sizeW 0 -centW 0 \
            --genomeInfo {input.genome_info} -g {input.bins}/*.fa &&
        date) 2> {log.err} > {log.out}
        """

rule final_mag_datasets:
    input:
        drep=rules.dRep.output.work,
        report=rules.pre_drep_report.output.report,
        all_bins=rules.collect_all_checkm2_bins.output.bins
    output:
        report=os.path.join(RESULTS_DIR, "bins", "final_mag_dataset", "final_MAG_report.tsv"),
        representatives=directory(os.path.join(RESULTS_DIR, "bins", "final_mag_dataset", "finalBins")),
        hq=directory(os.path.join(RESULTS_DIR, "bins", "final_mag_dataset", "finalBins_HQ")),
        representative_names=os.path.join(RESULTS_DIR, "bins", "final_mag_dataset", "final_representative_MAG_names.txt"),
        hq_names=os.path.join(RESULTS_DIR, "bins", "final_mag_dataset", "final_HQ_MAG_names.txt")
    message: "Annotating dRep membership and creating representative and HQ datasets"
    script:
        "../../scripts/build_final_mag_datasets.py"

checkpoint representative_mag_inventory:
    input:
        bins=rules.final_mag_datasets.output.representatives
    output:
        inventory=os.path.join(RESULTS_DIR, "bins", "final_mag_dataset", "representative_MAG_inventory.tsv")
    log: os.path.join(RESULTS_DIR, "logs", "representative_mag_inventory.log")
    message: "Validating and inventorying representative MAG FASTAs"
    shell:
        """(date && python scripts/build_mag_inventory.py \
            --bins {input.bins:q} \
            --output {output.inventory:q} && date) &> {log:q}"""

def representative_mag_paths():
    """Return native FASTA paths after the generated directory is inventoried."""
    import csv
    inventory = checkpoints.representative_mag_inventory.get().output.inventory
    with open(inventory) as handle:
        return {row["MAG"]: row["FASTA"] for row in csv.DictReader(handle, delimiter="\t")}


def representative_mag_ids():
    """Return representative MAG IDs in deterministic inventory order."""
    return list(representative_mag_paths())


rule statistics_mag_dataset:
    input:
        checkm=rules.collect_all_checkm2_bins.output.quality,
        qc_report=rules.pre_drep_report.output.report,
        gtdbtk_bac=rules.gtdbtk_pre_drep.output.bac,
        gtdbtk_arc=rules.gtdbtk_pre_drep.output.arc,
        clusters=rules.dRep.output.work
    output:
        statistics = os.path.join(RESULTS_DIR, "bins", "mag_characteristics", "statistics_mag_dataset.tsv"),
    log: os.path.join(RESULTS_DIR, "logs", "statistics_mag_dataset.log")
    message: "Combining CheckM2, GTDB-Tk, and dRep statistics for every MAG"
    shell:
        """(date && python scripts/build_mag_statistics.py \
            --checkm {input.checkm:q} \
            --qc-report {input.qc_report:q} \
            --gtdbtk-bac {input.gtdbtk_bac:q} \
            --gtdbtk-arc {input.gtdbtk_arc:q} \
            --clusters {input.clusters:q}/data_tables/Cdb.csv \
            --representatives {input.clusters:q}/dereplicated_genomes \
            --output {output.statistics:q} && date) &> {log:q}"""
