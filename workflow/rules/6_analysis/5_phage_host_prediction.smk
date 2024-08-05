# Downloading iphop database
rule db_iphop:
    output: directory(os.path.join(RESULTS_DIR, "dbs", "iPHoP.latest_rw"))
    log: os.path.join(RESULTS_DIR, "logs", "iphop_db.log")
    message: "Downloading the iphop database"
    shell:
        """(date && 
        cd $(dirname {output}) &&
        wget https://portal.nersc.gov/cfs/m342/iphop/db/iPHoP.latest_rw.tar.gz
        tar -zxvf iPHoP.latest_rw.tar.gz && 
        date) &> {log}"""

# iphop on viruses
rule iphop_viruses:
    output: os.path.join(RESULTS_DIR, "viruses", "iphop_for_all_viruses", "Host_prediction_to_genus_m90.csv")
    input: 
        viruses = os.path.join(RESULTS_DIR, "viruses", "final_set_virus", "all_viruses_dereplicated.fna"),
        db = rules.db_iphop.output
    log: os.path.join(RESULTS_DIR, "logs", "iphop_for_all_viruses.log")
    conda: os.path.join(ENV_DIR, "iphop.yaml")
    threads: config['iphop']['threads']    
    message: "Global host prediction for vMAGs"
    shell:
        """(date && 
        iphop predict --num_threads {threads} --fa_file {input.viruses} --db_dir {input.db} --out_dir $(dirname {output}) &&
        date) &> {log}"""
