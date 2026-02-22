# geNomad for taxonomies of viruses
rule taxonomy_all_viruses:
    output: os.path.join(RESULTS_DIR, "viruses", "final_set_virus", "all_viruses_genomad", "all_viruses_dereplicated_annotate", "all_viruses_dereplicated_taxonomy.tsv")
    input: 
        viruses = os.path.join(RESULTS_DIR, "viruses", "final_set_virus", "all_viruses_dereplicated.fna"),
        db = "/work/river/Databases/genomad_db/genomad_marker_metadata.tsv",
    conda: os.path.join(ENV_DIR, "viral_taxonomy.yaml")
    threads: config['genomad']['threads']
    log:
        os.path.join(RESULTS_DIR, "logs/genomad_taxonomy_all_viruses.log")
    message: "Finding the taxonomies of the viruses with geNomad"
    shell:
        "(date && genomad end-to-end --threads {threads} --disable-nn-classification {input.viruses} $(dirname $(dirname {output})) $(dirname {input.db}) && date) &> {log}"

# CheckV quality of all viruses
rule db_checkv:
    output: os.path.join(RESULTS_DIR, "dbs", "checkv-db-v1.5", "genome_db", "checkv_reps.dmnd")
    log: os.path.join(RESULTS_DIR, "logs/checkv_db.log")
    conda: os.path.join(ENV_DIR, "viral_detection.yaml")
    message: "Downloading the CheckV database"
    shell:
        """
        (date && mkdir -p $(dirname $(dirname {output})) && cd $(dirname $(dirname $(dirname {output}))) &&
        wget -nc https://portal.nersc.gov/CheckV/checkv-db-v1.5.tar.gz &&
        tar --skip-old-files -zxvf checkv-db-v1.5.tar.gz && 
        cd checkv-db-v1.5/genome_db && diamond makedb --in checkv_reps.faa --db checkv_reps && date) &> {log}
        """

rule checkv_all_viruses:
    output: 
        checkv_quality = os.path.join(RESULTS_DIR, "viruses", "final_set_virus", "all_viruses_checkv", "quality_summary.tsv"),
    input: 
        #db = rules.db_checkv.output,
        viruses = os.path.join(RESULTS_DIR, "viruses", "final_set_virus", "all_viruses_dereplicated.fna"),
    conda: os.path.join(ENV_DIR, "viral_detection.yaml")
    threads: config['checkv']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "final_checkv_for_all_viruses.log")
    message: "Running final CheckV"
    shell:
        """(date && checkv end_to_end -t {threads} -d /work/river/Databases/checkv-db-v1.5 {input.viruses} $(dirname {output.checkv_quality}) && date) &> {log}"""
