# Classify only the final prokaryotic dRep representatives.
rule gtdbtk_prokaryotic_representatives:
    input:
        bins=rules.final_prokaryotic_mag_datasets.output.representatives,
        database=config["gtdbtk"]["database"]
    output:
        work=directory(os.path.join(RESULTS_DIR, "bins", "taxonomy", "gtdbtk"))
    params:
        pplacer_cpus=config["gtdbtk"]["threads_pplacer"]
    threads: config["gtdbtk"]["threads"]
    conda: os.path.join(ENV_DIR, "binning_gtdbtk.yaml")
    log: os.path.join(RESULTS_DIR, "logs", "gtdbtk_prokaryotic_representatives.log")
    shell:
        """(date &&
        export GTDBTK_DATA_PATH={input.database:q} &&
        gtdbtk classify_wf --genome_dir {input.bins:q} --out_dir {output.work:q} \
            --extension fa --cpus {threads} --pplacer_cpus {params.pplacer_cpus} &&
        date) > {log:q} 2>&1"""

rule prokaryotic_mag_taxonomy:
    input:
        gtdbtk=rules.gtdbtk_prokaryotic_representatives.output.work,
        inventory=rules.representative_prokaryotic_mag_inventory.output.inventory
    output:
        taxonomy=os.path.join(RESULTS_DIR, "bins", "final_mag_dataset", "prokaryotic_MAG_taxonomy.tsv")
    log: os.path.join(RESULTS_DIR, "logs", "prokaryotic_mag_taxonomy.log")
    shell:
        """python scripts/collect_prokaryotic_mag_taxonomy.py --gtdbtk {input.gtdbtk:q} \
            --inventory {input.inventory:q} --output {output.taxonomy:q} > {log:q} 2>&1"""

# Native MetaEuk identifiers and contig database are required by taxtocontig.
rule metaeuk_reference_taxonomy:
    input:
        database=config["metaeuk"]["database"],
        mapping=config["metaeuk"]["database"] + "_mapping",
        taxonomy=config["metaeuk"]["database"] + "_taxonomy"
    output:
        report=os.path.join(RESULTS_DIR, "bins", "taxonomy", "metaeuk", "reference_taxonomy.tsv")
    threads: config["metaeuk"]["threads"]
    conda: os.path.join(ENV_DIR, "metaeuk.yaml")
    log: os.path.join(RESULTS_DIR, "logs", "metaeuk_reference_taxonomy.log")
    shell:
        """metaeuk taxonomyreport {input.database:q} {input.database:q} {output.report:q} \
            --report-mode 0 > {log:q} 2>&1"""

rule metaeuk_taxonomy_per_mag:
    input:
        contigs=rules.metaeuk_contigs_per_mag.output.database,
        proteins=rules.metaeuk_per_mag.output.faa,
        headers=rules.metaeuk_per_mag.output.headers,
        database=config["metaeuk"]["database"],
        mapping=config["metaeuk"]["database"] + "_mapping",
        taxonomy=config["metaeuk"]["database"] + "_taxonomy"
    output:
        predictions=os.path.join(RESULTS_DIR, "bins", "taxonomy", "metaeuk", "{mag}", "taxonomy_tax_per_pred.tsv"),
        contigs=os.path.join(RESULTS_DIR, "bins", "taxonomy", "metaeuk", "{mag}", "taxonomy_tax_per_contig.tsv")
    params:
        prefix=lambda wc, output: os.path.join(os.path.dirname(output.predictions), "taxonomy"),
        tmp=os.path.join(TMP_DIR, "metaeuk", "{mag}", "taxonomy"),
        majority=config["metaeuk"]["taxonomy_majority"],
        lca_mode=config["metaeuk"]["taxonomy_lca_mode"],
        memory=config["metaeuk"]["memory"]
    threads: config["metaeuk"]["threads"]
    conda: os.path.join(ENV_DIR, "metaeuk.yaml")
    log: os.path.join(RESULTS_DIR, "logs", "metaeuk_taxonomy_{mag}.log")
    shell:
        """mkdir -p $(dirname {output.predictions:q})
        rm -rf {params.tmp:q}
        mkdir -p {params.tmp:q}
        rm -f {output.predictions:q} {output.contigs:q}
        if [ -s {input.proteins:q} ]; then
            metaeuk taxtocontig {input.contigs:q}/contigs {input.proteins:q} \
                {input.headers:q} {input.database:q} {params.prefix:q} {params.tmp:q} \
                --majority {params.majority} --tax-lineage 2 --lca-mode {params.lca_mode} \
                --threads {threads} --remove-tmp-files 1 --split-memory-limit {params.memory} > {log:q} 2>&1
        else
            touch {output.predictions:q} {output.contigs:q}
            echo 'No predicted proteins; taxonomy is unclassified.' > {log:q}
        fi"""


def eukaryotic_metaeuk_taxonomy_inputs(wildcards):
    import csv
    inventory = checkpoints.representative_eukaryotic_mag_inventory.get().output.inventory
    with open(inventory) as handle:
        names = [row["MAG"] for row in csv.DictReader(handle, delimiter="\t")]
    if not names:
        return []
    return [rules.metaeuk_reference_taxonomy.output.report, *expand(
        [rules.metaeuk_taxonomy_per_mag.output.predictions,
         rules.metaeuk_taxonomy_per_mag.output.contigs], mag=names)]


rule eukaryotic_mag_taxonomy:
    input:
        assignments=eukaryotic_metaeuk_taxonomy_inputs,
        inventory=rules.representative_eukaryotic_mag_inventory.output.inventory,
        quality=rules.final_eukaryotic_mag_dataset.output.report
    output:
        taxonomy=os.path.join(RESULTS_DIR, "bins", "final_mag_dataset", "eukaryotic_MAG_taxonomy.tsv")
    params:
        reports=os.path.join(RESULTS_DIR, "bins", "taxonomy", "metaeuk"),
        majority=config["metaeuk"]["taxonomy_majority"]
    log: os.path.join(RESULTS_DIR, "logs", "eukaryotic_mag_taxonomy.log")
    shell:
        """python scripts/collect_eukaryotic_mag_taxonomy.py --metaeuk {params.reports:q} \
            --inventory {input.inventory:q} --quality {input.quality:q} \
            --majority {params.majority} --output {output.taxonomy:q} > {log:q} 2>&1"""
