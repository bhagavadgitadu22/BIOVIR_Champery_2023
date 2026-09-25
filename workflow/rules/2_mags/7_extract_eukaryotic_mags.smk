# Recover whole, predominantly eukaryotic raw bins not fully represented in MetaWRAP's selection.
rule extract_eukaryotic_candidates:
    input:
        refined=rules.metawrap_refinement.output.bins,
        metabat2=rules.metabat2.output,
        comebin=rules.comebin.output,
        metacat=rules.metacat_bins_only.output.folder,
        domain_report=rules.bin_domain_report_per_assembly.output
    output:
        bins=directory(os.path.join(RESULTS_DIR, "bins", "eukaryotic", "candidates", "{assembly}", "bins")),
        report=os.path.join(RESULTS_DIR, "bins", "eukaryotic", "candidates", "{assembly}", "selection.tsv")
    params:
        policy=config["eukaryotic_mags"]["candidate_policy"],
        min_eukaryote_fraction=config["eukaryotic_mags"]["min_eukaryote_fraction"]
    log: os.path.join(RESULTS_DIR, "logs", "eukaryotic", "candidates_{assembly}.log")
    shell:
        """python scripts/eukaryotic_mag_pipeline.py extract --assembly {wildcards.assembly:q} \
            --refined {input.refined:q} --metabat2 {input.metabat2:q} \
            --comebin {input.comebin:q} --metacat {input.metacat:q} \
            --domain-report {input.domain_report:q} --min-eukaryote-fraction {params.min_eukaryote_fraction} \
            --policy {params.policy:q} --bins {output.bins:q} --report {output.report:q} > {log:q} 2>&1"""

checkpoint eukaryotic_candidate_inventory:
    input:
        reports=expand(rules.extract_eukaryotic_candidates.output.report, assembly=SAMPLES_MAG),
        bins=expand(rules.extract_eukaryotic_candidates.output.bins, assembly=SAMPLES_MAG)
    output:
        inventory=os.path.join(RESULTS_DIR, "bins", "eukaryotic", "candidate_inventory.tsv"),
        report=os.path.join(RESULTS_DIR, "bins", "eukaryotic", "candidate_selection.tsv")
    log: os.path.join(RESULTS_DIR, "logs", "eukaryotic", "candidate_inventory.log")
    shell:
        """python scripts/eukaryotic_mag_pipeline.py inventory --reports {input.reports:q} \
            --inventory {output.inventory:q} --report {output.report:q} > {log:q} 2>&1"""

def eukaryotic_candidate_paths():
    import csv
    inventory = checkpoints.eukaryotic_candidate_inventory.get().output.inventory
    with open(inventory) as handle:
        return {row["Name"]: row["FASTA"] for row in csv.DictReader(handle, delimiter="\t")}

rule eukcc_per_mag:
    input:
        fasta=lambda wildcards: eukaryotic_candidate_paths()[wildcards.mag],
        database=config["eukcc"]["database"]
    output:
        quality=os.path.join(RESULTS_DIR, "bins", "eukaryotic", "eukcc", "{mag}", "quality.tsv"),
        work=directory(os.path.join(RESULTS_DIR, "bins", "eukaryotic", "eukcc", "{mag}", "raw"))
    conda: os.path.join(ENV_DIR, "eukcc.yaml")
    threads: config["eukcc"]["threads"]
    log: os.path.join(RESULTS_DIR, "logs", "eukaryotic", "eukcc_{mag}.log")
    shell:
        """python scripts/eukaryotic_mag_pipeline.py assess --fasta {input.fasta:q} --database {input.database:q} \
            --threads {threads} --work {output.work:q} --output {output.quality:q} > {log:q} 2>&1"""

def eukaryotic_quality_reports(wildcards):
    return expand(rules.eukcc_per_mag.output.quality, mag=sorted(eukaryotic_candidate_paths()))

rule prepare_eukaryotic_drep:
    input:
        inventory=rules.eukaryotic_candidate_inventory.output.inventory,
        quality=eukaryotic_quality_reports
    output:
        bins=directory(os.path.join(RESULTS_DIR, "bins", "eukaryotic", "qc", "passing_bins")),
        report=os.path.join(RESULTS_DIR, "bins", "eukaryotic", "qc", "EukCC_report.tsv"),
        genome_info=os.path.join(RESULTS_DIR, "bins", "eukaryotic", "qc", "drep_genome_info.csv")
    params:
        completeness=config["eukaryotic_mags"]["completeness"],
        contamination=config["eukaryotic_mags"]["contamination"]
    log: os.path.join(RESULTS_DIR, "logs", "eukaryotic", "prepare_drep.log")
    shell:
        """python scripts/eukaryotic_mag_pipeline.py prepare --inventory {input.inventory:q} --quality {input.quality:q} \
            --completeness {params.completeness} --contamination {params.contamination} \
            --bins {output.bins:q} --report {output.report:q} --genome-info {output.genome_info:q} > {log:q} 2>&1"""

rule eukaryotic_dRep:
    input:
        bins=rules.prepare_eukaryotic_drep.output.bins,
        genome_info=rules.prepare_eukaryotic_drep.output.genome_info
    output:
        work=directory(os.path.join(RESULTS_DIR, "bins", "eukaryotic", "dRep"))
    params:
        completeness=config["eukaryotic_mags"]["completeness"],
        contamination=config["eukaryotic_mags"]["contamination"],
        ani=config["eukaryotic_drep"]["ani"],
        coverage=config["eukaryotic_drep"]["coverage"]
    conda: os.path.join(ENV_DIR, "binning_drep.yaml")
    threads: config["eukaryotic_drep"]["threads"]
    log: os.path.join(RESULTS_DIR, "logs", "eukaryotic", "drep.log")
    shell:
        """python scripts/eukaryotic_mag_pipeline.py dereplicate --bins {input.bins:q} --genome-info {input.genome_info:q} \
            --work {output.work:q} --threads {threads} --completeness {params.completeness} \
            --contamination {params.contamination} --ani {params.ani} --coverage {params.coverage} > {log:q} 2>&1"""

rule final_eukaryotic_mag_dataset:
    input:
        report=rules.prepare_eukaryotic_drep.output.report,
        drep=rules.eukaryotic_dRep.output.work
    output:
        representatives=directory(os.path.join(RESULTS_DIR, "bins", "final_mag_dataset", "finalEukaryoticBins")),
        report=os.path.join(RESULTS_DIR, "bins", "final_mag_dataset", "final_eukaryotic_MAG_report.tsv"),
    log: os.path.join(RESULTS_DIR, "logs", "eukaryotic", "final_dataset.log")
    shell:
        """python scripts/eukaryotic_mag_pipeline.py finalize --report {input.report:q} --drep {input.drep:q} \
            --bins {output.representatives:q} --final-report {output.report:q} > {log:q} 2>&1"""

checkpoint representative_eukaryotic_mag_inventory:
    input:
        bins=rules.final_eukaryotic_mag_dataset.output.representatives
    output:
        inventory=os.path.join(RESULTS_DIR, "bins", "final_mag_dataset", "eukaryotic", "representative_MAG_inventory.tsv")
    log: os.path.join(RESULTS_DIR, "logs", "eukaryotic", "representative_mag_inventory.log")
    shell:
        """python scripts/build_mag_inventory.py --bins {input.bins:q} \
            --output {output.inventory:q} --allow-empty > {log:q} 2>&1"""

