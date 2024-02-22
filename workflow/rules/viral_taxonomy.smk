rule launch_viral_quest:
    input:
        coverages = os.path.join(RESULTS_DIR, "viruses", "coverm", "coverm_viral_coverages_filtered.tsv"),
        taxonomies = os.path.join(RESULTS_DIR, "viruses", "genomad", "HQ_viruses_dereplicated_annotate", "HQ_viruses_dereplicated_taxonomy.tsv")

# geNomad for taxonomies of viruses
rule db_genomad:
    output: os.path.join(RESULTS_DIR, "dbs", "genomad_db", "genomad_marker_metadata.tsv")
    log: os.path.join(RESULTS_DIR, "logs/genomad_db.log")
    conda: os.path.join(ENV_DIR, "viral_taxonomy.yaml")
    message: "Downloading the geNomad database"
    shell:
        """
        (date && cd $(dirname $(dirname {output})) &&
        wget -nc https://zenodo.org/records/10594875/files/genomad_db_v1.7.tar.gz && 
        tar --skip-old-files -zxvf genomad_db_v1.7.tar.gz && date) &> {log}
        """

rule taxonomy_viruses:
    output: os.path.join(RESULTS_DIR, "viruses", "genomad", "HQ_viruses_dereplicated_annotate", "HQ_viruses_dereplicated_taxonomy.tsv")
    input: 
        viruses = os.path.join(RESULTS_DIR, "viruses", "final_set_virus", "HQ_viruses_dereplicated.fna"),
        db = os.path.join(RESULTS_DIR, "dbs", "genomad_db", "genomad_marker_metadata.tsv"),
    conda: os.path.join(ENV_DIR, "viral_taxonomy.yaml")
    threads: config['genomad']['threads']
    log:
        os.path.join(RESULTS_DIR, "logs/coverm_filter.log")
    message: "Finding the taxonomies of the viruses with geNomad"
    shell:
        "(date && genomad end-to-end --threads {threads} --disable-nn-classification {input.viruses} $(dirname $(dirname {output})) $(dirname {input.db}) && date) &> {log}"
