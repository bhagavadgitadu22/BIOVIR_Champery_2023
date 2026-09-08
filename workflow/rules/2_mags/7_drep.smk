rule dereplicate:
    input:
        os.path.join(RESULTS_DIR, "bins/finalBins")
    output:
        touch("status/dereplicate.done")

rule dRep_prepare:
    output:
        genome_info=os.path.join(RESULTS_DIR, "bins/qc/pre_drep/drep_genome_info.csv")
    input:
        report=rules.pre_drep_report.output.report
    message:
        "Converting all rows of the pre-dRep report to genomeInfo format"
    script:
        "../../scripts/pre_drep_to_drep.py"

rule dRep:
    output:
        work=directory(os.path.join(RESULTS_DIR, "bins/dRep"))
    input:
        bins=rules.collect_all_checkm2_bins.output.bins,
        genome_info=rules.dRep_prepare.output.genome_info
    conda:
        os.path.join(ENV_DIR, "binning_drep.yaml")
    log:
        out=os.path.join(RESULTS_DIR, "logs/drep/drep.out.log"),
        err=os.path.join(RESULTS_DIR, "logs/drep/drep.err.log")
    params:
        ani=config["dRep"]["ani"],
        coverage=config["dRep"]["coverage"]
    threads:
        config["dRep"]["threads"]
    message:
        "Clustering all MAGs and selecting representatives by intactness score"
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
    output:
        report=os.path.join(RESULTS_DIR, "bins/final_set_bins/final_MAG_report.tsv"),
        representatives=directory(os.path.join(RESULTS_DIR, "bins/final_set_bins/finalBins")),
        hq=directory(os.path.join(RESULTS_DIR, "bins/final_set_bins/finalBins_HQ")),
        representative_names=os.path.join(RESULTS_DIR, "bins/final_set_bins/final_representative_MAG_names.txt"),
        hq_names=os.path.join(RESULTS_DIR, "bins/final_set_bins/final_HQ_MAG_names.txt")
    input:
        drep=rules.dRep.output.work,
        report=rules.pre_drep_report.output.report,
        all_bins=rules.collect_all_checkm2_bins.output.bins
    message:
        "Annotating dRep membership and creating representative and HQ datasets"
    script:
        "../../scripts/build_final_mag_datasets.py"

checkpoint merge_contigs_mags:
    output:
        directory(os.path.join(RESULTS_DIR, "bins/final_set_bins/finalMergedBins"))
    input:
        os.path.join(RESULTS_DIR, "bins/final_set_bins/finalBins")
    log:
        os.path.join(RESULTS_DIR, "logs/merge_contigs_mags.log")
    shell:
        """
        (date && mkdir -p {output} &&
        for fasta in {input}/*.fa; do
            python scripts/merging_contigs.py "$fasta" {output}/"$(basename "$fasta")"
        done && date) &> {log}
        """

rule concatenate_mags:
    output:
        os.path.join(RESULTS_DIR, "bins/final_set_bins/concat_mags.fa")
    input:
        os.path.join(RESULTS_DIR, "bins/final_set_bins/finalMergedBins")
    log:
        os.path.join(RESULTS_DIR, "logs/concat/merge_contigs_mags.log")
    message:
        "Concatenating all dereplicated MAGs"
    shell:
        """(date && (for fasta in {input}/*.fa; do echo; cat "$fasta"; done) > {output} && date) &> {log}"""

rule statistics_mag_dataset:
    output:
        statistics = os.path.join(RESULTS_DIR, "bins", "final_set_bins", "statistics_mag_dataset.tsv"),
    input:
        checkm=rules.collect_all_checkm2_bins.output.quality,
        gtdbtk_bac=rules.gtdbtk_pre_drep.output.bac,
        gtdbtk_arc=rules.gtdbtk_pre_drep.output.arc,
        clusters=rules.dRep.output.work
    conda: os.path.join(ENV_DIR, "dereplication.yaml")
    log: os.path.join(RESULTS_DIR, "logs", "statistics_mag_dataset.log")
    message: "Combining CheckM2, GTDB-Tk, and dRep statistics for every MAG"
    shell:
        """(date && python scripts/build_mag_statistics.py \
            --checkm {input.checkm:q} \
            --gtdbtk-bac {input.gtdbtk_bac:q} \
            --gtdbtk-arc {input.gtdbtk_arc:q} \
            --clusters {input.clusters:q}/data_tables/Cdb.csv \
            --representatives {input.clusters:q}/dereplicated_genomes \
            --output {output.statistics:q} && date) &> {log:q}"""
