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
        """python scripts/extract_eukaryotic_candidates.py --assembly {wildcards.assembly:q} \
            --refined {input.refined:q} --metabat2 {input.metabat2:q} \
            --comebin {input.comebin:q} --metacat {input.metacat:q} \
            --domain-report {input.domain_report:q} --min-eukaryote-fraction {params.min_eukaryote_fraction} \
            --policy {params.policy:q} --bins {output.bins:q} --report {output.report:q} > {log:q} 2>&1"""

rule eukcc:
    input:
        bins=rules.extract_eukaryotic_candidates.output.bins,
        database=config["eukcc"]["database"]
    output:
        work=directory(os.path.join(RESULTS_DIR, "bins", "eukaryotic", "eukcc", "{assembly}", "raw"))
    conda: os.path.join(ENV_DIR, "eukcc.yaml")
    threads: config["eukcc"]["threads"]
    log: os.path.join(RESULTS_DIR, "logs", "eukaryotic", "eukcc_{assembly}.log")
    # Assess the original candidates without generating merged bins.
    shell:
        """(date &&
        mkdir -p {output.work:q} &&
        if compgen -G "{input.bins}/*.fa" > /dev/null; then
            eukcc folder --DNA --n_combine 0 --db {input.database:q} --threads {threads} --out {output.work:q} {input.bins:q}
        else
            printf 'bin\tcompleteness\tcontamination\tncbi_lng\n' > {output.work:q}/eukcc.csv
        fi &&
        date) &> {log}
        """

rule prepare_eukaryotic_drep:
    input:
        selections=expand(rules.extract_eukaryotic_candidates.output.report, assembly=SAMPLES_MAG),
        candidate_bins=expand(rules.extract_eukaryotic_candidates.output.bins, assembly=SAMPLES_MAG),
        results=expand(rules.eukcc.output.work, assembly=SAMPLES_MAG)
    output:
        bins=directory(os.path.join(RESULTS_DIR, "bins", "eukaryotic", "qc", "all_assessed_bins")),
        report=os.path.join(RESULTS_DIR, "bins", "eukaryotic", "qc", "EukCC_report.tsv"),
        genome_info=os.path.join(RESULTS_DIR, "bins", "eukaryotic", "qc", "drep_genome_info.csv")
    params:
        assemblies=SAMPLES_MAG,
        completeness=config["eukaryotic_mags"]["completeness"],
        contamination=config["eukaryotic_mags"]["contamination"]
    log: os.path.join(RESULTS_DIR, "logs", "eukaryotic", "prepare_drep.log")
    shell:
        """python scripts/prepare_eukaryotic_drep.py --assemblies {params.assemblies:q} --selections {input.selections:q} \
            --candidate-bins {input.candidate_bins:q} --results {input.results:q} \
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
        """
        (date &&
        python scripts/run_eukaryotic_drep.py --work {output.work:q} --threads {threads} \
            --completeness {params.completeness} --contamination {params.contamination} \
            --ani {params.ani} --coverage {params.coverage} \
            --genome-info {input.genome_info:q} --bins {input.bins:q} &&
        date) &> {log}
        """

rule final_eukaryotic_mag_dataset:
    input:
        report=rules.prepare_eukaryotic_drep.output.report,
        drep=rules.eukaryotic_dRep.output.work
    output:
        representatives=directory(os.path.join(RESULTS_DIR, "bins", "final_mag_dataset", "finalEukaryoticBins")),
        report=os.path.join(RESULTS_DIR, "bins", "final_mag_dataset", "final_eukaryotic_MAG_report.tsv"),
    log: os.path.join(RESULTS_DIR, "logs", "eukaryotic", "final_dataset.log")
    shell:
        """python scripts/build_final_eukaryotic_mag_dataset.py --report {input.report:q} --drep {input.drep:q} \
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
