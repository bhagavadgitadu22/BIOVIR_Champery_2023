# Annotation of each MAG
rule db_bakta:
    output: os.path.join(RESULTS_DIR, "dbs", "Bakta2", "db")
    log: os.path.join(RESULTS_DIR, "logs/bakta_db.log")
    conda: os.path.join(ENV_DIR, "bakta.yaml")
    message: "Downloading the Bakta database"
    shell:
        """
        (date && bakta_db download --output ${dirname {output}} --type full &&
        amrfinder_update --force_update --database {output}/amrfinderplus-db && date) &> {log}
        """

rule bakta_per_mag:
    output: os.path.join(RESULTS_DIR, "bins", "bakta", "bakta_{mag}", "{mag}_CDS.ffn")
    input: 
        mag = os.path.join(RESULTS_DIR, "bins", "mergedFinalBins", "{mag}.fa"),
        db = rules.db_bakta.output
    log: os.path.join(RESULTS_DIR, "logs", "bakta_{mag}.log")
    conda: os.path.join(ENV_DIR, "bakta.yaml")
    threads: config["bakta"]["threads"]
    message: "Running bakta on each MAG separately"
    shell:
        """(date && bakta --db {input.db} --verbose --output ${dirname {output}} --prefix {wildcards.mag} --meta --threads {threads} {input.mag} && date) &> {log}"""
