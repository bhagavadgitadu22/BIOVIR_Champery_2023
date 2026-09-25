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

checkpoint eukaryotic_candidate_inventory:
    input:
        reports=expand(rules.extract_eukaryotic_candidates.output.report, assembly=SAMPLES_MAG),
        bins=expand(rules.extract_eukaryotic_candidates.output.bins, assembly=SAMPLES_MAG)
    output:
        inventory=os.path.join(RESULTS_DIR, "bins", "eukaryotic", "candidate_inventory.tsv"),
        report=os.path.join(RESULTS_DIR, "bins", "eukaryotic", "candidate_selection.tsv")
    log: os.path.join(RESULTS_DIR, "logs", "eukaryotic", "candidate_inventory.log")
    shell:
        """python scripts/collect_eukaryotic_candidates.py --reports {input.reports:q} \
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
        work=directory(os.path.join(RESULTS_DIR, "bins", "eukaryotic", "eukcc", "{mag}", "raw"))
    conda: os.path.join(ENV_DIR, "eukcc.yaml")
    threads: config["eukcc"]["threads"]
    log: os.path.join(RESULTS_DIR, "logs", "eukaryotic", "eukcc_{mag}.log")
    shell:
        r"""
        (
        rm -rf {output.work:q}
        mkdir -p {output.work:q}
        status=0
        eukcc single --DNA --db {input.database:q} --threads {threads} \
            --out {output.work:q} {input.fasta:q} || status=$?
        case "$status" in
            0|201|204) printf '%s\n' "$status" > {output.work:q}/exit_code.txt ;;
            *) exit "$status" ;;
        esac
        ) > {log:q} 2>&1
        """

def eukaryotic_result_directories(wildcards):
    return expand(rules.eukcc_per_mag.output.work, mag=sorted(eukaryotic_candidate_paths()))

rule prepare_eukaryotic_drep:
    input:
        inventory=rules.eukaryotic_candidate_inventory.output.inventory,
        results=eukaryotic_result_directories
    output:
        bins=directory(os.path.join(RESULTS_DIR, "bins", "eukaryotic", "qc", "passing_bins")),
        report=os.path.join(RESULTS_DIR, "bins", "eukaryotic", "qc", "EukCC_report.tsv"),
        genome_info=os.path.join(RESULTS_DIR, "bins", "eukaryotic", "qc", "drep_genome_info.csv")
    params:
        completeness=config["eukaryotic_mags"]["completeness"],
        contamination=config["eukaryotic_mags"]["contamination"]
    log: os.path.join(RESULTS_DIR, "logs", "eukaryotic", "prepare_drep.log")
    shell:
        """python scripts/prepare_eukaryotic_drep.py --inventory {input.inventory:q} --results {input.results:q} \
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
        r"""
        (
        rm -rf {output.work:q}
        mkdir -p {output.work:q}
        shopt -s nullglob
        genomes=({input.bins:q}/*.fa)
        count=${{#genomes[@]}}
        if [ "$count" -gt 1 ]; then
            dRep dereplicate {output.work:q} -p {threads} \
                -comp {params.completeness} -con {params.contamination} -l 0 \
                -sa {params.ani} -nc {params.coverage} \
                -comW 1 -conW 5 -strW 0 -N50W 0.5 -sizeW 0 -centW 0 \
                --genomeInfo {input.genome_info:q} -g "${{genomes[@]}}"
            mode=dRep
        else
            mkdir -p {output.work:q}/data_tables {output.work:q}/dereplicated_genomes
            printf 'genome,secondary_cluster\n' > {output.work:q}/data_tables/Cdb.csv
            mode=empty
            if [ "$count" -eq 1 ]; then
                cp "${{genomes[0]}}" {output.work:q}/dereplicated_genomes/
                printf '%s,1_1\n' "$(basename "${{genomes[0]}}")" >> {output.work:q}/data_tables/Cdb.csv
                mode=singleton
            fi
        fi
        printf 'Input_count\tMode\n%s\t%s\n' "$count" "$mode" > {output.work:q}/run_status.tsv
        ) > {log:q} 2>&1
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
