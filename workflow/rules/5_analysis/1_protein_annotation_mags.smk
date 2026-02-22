# Annotation of each MAG
rule db_bakta:
    output: os.path.join(DATABASES_DIR, "Bakta2", "db")
    log: os.path.join(RESULTS_DIR, "logs/bakta_db.log")
    conda: os.path.join(ENV_DIR, "bakta.yaml")
    message: "Downloading the Bakta database"
    shell:
        """
        (date && bakta_db download --output $(dirname {output}) --type full &&
        amrfinder_update --force_update --database {output}/amrfinderplus-db && date) &> {log}
        """

rule bakta_per_mag:
    output: os.path.join(RESULTS_DIR, "bins", "bakta", "bakta_{mag}", "{mag}.faa")
    input: 
        mag = os.path.join(RESULTS_DIR, "bins", "finalMergedBins", "{mag}.fa"),
        db = rules.db_bakta.output
    log: os.path.join(RESULTS_DIR, "logs", "bakta_{mag}.log")
    conda: os.path.join(ENV_DIR, "bakta.yaml")
    threads: config['bakta']['threads']
    message: "Running bakta on each MAG separately"
    shell:
        """(date && 
        bakta --threads {threads} --db {input.db} --verbose --force --output $(dirname {output}) --prefix {wildcards.mag} --meta {input.mag} && 
        date) &> {log}"""

def outputs_bakta_mags(wildcards):
    checkpoint_output = checkpoints.merge_contigs_mags.get(**wildcards).output[0]
    wildcard_matches = glob_wildcards(os.path.join(checkpoint_output, "{i}.fa"))
    output_paths = [os.path.join(RESULTS_DIR, "bins", "bakta", f"bakta_{i}", f"{i}.faa") for i in wildcard_matches.i]
    return output_paths

rule annotate_all_mags:
    input: outputs_bakta_mags
