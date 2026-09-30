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

# Reuse predicted proteins, retaining one FASTA per final eukaryotic representative.
def eukaryotic_representative_proteins(wildcards):
    import csv
    inventory = checkpoints.representative_eukaryotic_mag_inventory.get().output.inventory
    with open(inventory) as handle:
        names = [row["MAG"] for row in csv.DictReader(handle, delimiter="\t")]
    return expand(rules.prepare_mag_genes.output.faa, mag=names)

rule collect_eukulele_proteins:
    input: eukaryotic_representative_proteins
    output: directory(os.path.join(RESULTS_DIR, "bins", "taxonomy", "eukulele_proteins"))
    shell:
        """rm -rf {output:q}
        mkdir -p {output:q}
        for protein in {input:q}; do
            cp "$protein" {output:q}/
        done"""

rule eukulele_representatives:
    input:
        proteins=rules.collect_eukulele_proteins.output,
        reference=lambda wc: ([os.path.join(config["eukulele"]["database"], filename)
            for filename in (config["eukulele"]["ref_fasta"], config["eukulele"]["tax_table"],
                             config["eukulele"]["protein_map"])]
            if eukaryotic_representative_proteins(wc) else [])
    output:
        work=directory(os.path.join(RESULTS_DIR, "bins", "taxonomy", "eukulele"))
    params:
        reference=config["eukulele"]["database"],
        ref_fasta=config["eukulele"]["ref_fasta"],
        tax_table=config["eukulele"]["tax_table"],
        protein_map=config["eukulele"]["protein_map"],
        consensus=config["eukulele"]["consensus_cutoff"]
    threads: config["eukulele"]["threads"]
    conda: os.path.join(ENV_DIR, "eukulele.yaml")
    log: os.path.join(RESULTS_DIR, "logs", "eukulele_representatives.log")
    shell:
        r"""
        (
        proteins=$(realpath {input.proteins:q})
        reference=$(realpath -m {params.reference:q})
        rm -rf {output.work:q}
        mkdir -p {output.work:q}
        cd {output.work:q}
        shopt -s nullglob
        fastas=("$proteins"/*.faa)
        if [ "${{#fastas[@]}}" -gt 0 ]; then
            EUKulele --sample_dir "$proteins" -m mags --out_dir results \
                --reference_dir "$reference" --ref_fasta {params.ref_fasta:q} \
                --tax_table {params.tax_table:q} --protein_map {params.protein_map:q} \
                --alignment_choice diamond --protein_extension faa --CPUs {threads} \
                --consensus_cutoff {params.consensus} --no_busco
        else
            mkdir -p results/max_level_mags
        fi
        ) > {log:q} 2>&1
        """

rule eukaryotic_mag_taxonomy:
    input:
        eukulele=rules.eukulele_representatives.output.work,
        inventory=rules.representative_eukaryotic_mag_inventory.output.inventory,
        quality=rules.final_eukaryotic_mag_dataset.output.report
    output:
        taxonomy=os.path.join(RESULTS_DIR, "bins", "final_mag_dataset", "eukaryotic_MAG_taxonomy.tsv")
    log: os.path.join(RESULTS_DIR, "logs", "eukaryotic_mag_taxonomy.log")
    shell:
        """python scripts/collect_eukaryotic_mag_taxonomy.py --eukulele {input.eukulele:q} \
            --inventory {input.inventory:q} --quality {input.quality:q} \
            --output {output.taxonomy:q} > {log:q} 2>&1"""
