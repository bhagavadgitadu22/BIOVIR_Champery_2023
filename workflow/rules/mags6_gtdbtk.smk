rule launch_mag_quest:
    input:
        coverages = os.path.join(RESULTS_DIR, "bins", "coverm/coverm_mags_coverages_filtered.tsv"),
        taxonomies = os.path.join(RESULTS_DIR, "bins", "gtdbtk_final/classify/gtdbtk.bac120.summary.tsv")

# GTDBTk taxonomy
rule db_gtdbtk:
    output: os.path.join(RESULTS_DIR, "dbs", "gtdbtk_r214_data")
    log: os.path.join(RESULTS_DIR, "logs/gtdbtk_db.log")
    conda: os.path.join(ENV_DIR, "binning_gtdbtk.yaml")
    threads: config["gtdbtk"]["threads"]
    message: "Downloading the GTDBTk database"
    shell:
        """
        (date && cd $(dirname $(dirname {output})) &&
        wget -nc https://data.gtdb.ecogenomic.org/releases/release214/214.0/auxillary_files/gtdbtk_r214_data.tar.gz &&
        tar --skip-old-files -zxvf gtdbtk_r214_data.tar.gz && date) &> {log}
        """

rule gtdbtk:
    output: os.path.join(RESULTS_DIR, "bins/gtdbtk_final/classify/gtdbtk.bac120.summary.tsv")
    input: 
        bins=rules.dRep.output.final,
        db="/work/river/Databases/GTDBTk/release214/"
    log: os.path.join(RESULTS_DIR, "logs/gtdbtk.log")
    conda: os.path.join(ENV_DIR, "binning_gtdbtk.yaml")
    threads: config["gtdbtk"]["threads"]
    message: "Running GTDB on MAGs"
    shell:
        """(date && export GTDBTK_DATA_PATH={input.db} && 
        gtdbtk classify_wf --cpus {threads} -x fa --genome_dir {input.bins} --out_dir $(dirname $(dirname {output})) --mash_db $(dirname $(dirname {output})) &&
        date) &> {log}"""
