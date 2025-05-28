# geNomad for taxonomies of viruses
rule taxonomy_viruses:
    output: os.path.join(RESULTS_DIR, "viruses", "final_set_virus", "{completeness}_viruses_genomad", "{completeness}_viruses_dereplicated_annotate", "{completeness}_viruses_dereplicated_taxonomy.tsv")
    input: 
        viruses = os.path.join(RESULTS_DIR, "viruses", "final_set_virus", "{completeness}_viruses_dereplicated.fna"),
        db = os.path.join(RESULTS_DIR, "dbs", "genomad_db", "genomad_marker_metadata.tsv"),
    conda: os.path.join(ENV_DIR, "viral_taxonomy.yaml")
    threads: config['genomad']['threads']
    log:
        os.path.join(RESULTS_DIR, "logs/genomad_taxonomy_{completeness}_viruses.log")
    message: "Finding the taxonomies of the viruses with geNomad"
    shell:
        "(date && genomad end-to-end --threads {threads} --disable-nn-classification {input.viruses} $(dirname $(dirname {output})) $(dirname {input.db}) && date) &> {log}"

rule final_checkv:
    output: 
        checkv_quality = os.path.join(RESULTS_DIR, "viruses", "final_set_virus", "{completeness}_viruses_checkv", "quality_summary.tsv"),
    input: 
        #db = rules.db_checkv.output,
        viruses = os.path.join(RESULTS_DIR, "viruses", "final_set_virus", "{completeness}_viruses_dereplicated.fna"),
    conda: os.path.join(ENV_DIR, "viral_detection.yaml")
    threads: config['checkv']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "final_checkv_for_{completeness}_viruses.log")
    message: "Running final CheckV"
    shell:
        """(date && checkv end_to_end -t {threads} -d /work/river/Databases/checkv-db-v1.5 {input.viruses} $(dirname {output.checkv_quality}) && date) &> {log}"""
