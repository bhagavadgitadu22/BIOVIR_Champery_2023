# Both final representative sets drive MAG analysis; iPHoP keeps its prokaryotic input.
checkpoint combined_mag_inventory:
    input:
        prokaryotic=rules.representative_prokaryotic_mag_inventory.output.inventory,
        eukaryotic=rules.representative_eukaryotic_mag_inventory.output.inventory
    output:
        inventory=os.path.join(RESULTS_DIR, "bins", "final_mag_dataset", "combined", "representative_MAG_inventory.tsv"),
        bins=directory(os.path.join(RESULTS_DIR, "bins", "final_mag_dataset", "combined", "bins"))
    log: os.path.join(RESULTS_DIR, "logs", "combined_mag_inventory.log")
    shell:
        """python scripts/build_combined_mag_inventory.py --prokaryotic {input.prokaryotic:q} \
            --eukaryotic {input.eukaryotic:q} --inventory {output.inventory:q} \
            --bins {output.bins:q} > {log:q} 2>&1"""

def analysis_mag_inventory():
    import csv
    inventory = checkpoints.combined_mag_inventory.get().output.inventory
    with open(inventory) as handle:
        return {row["MAG"]: row for row in csv.DictReader(handle, delimiter="\t")}

def analysis_mag_ids():
    return list(analysis_mag_inventory())
