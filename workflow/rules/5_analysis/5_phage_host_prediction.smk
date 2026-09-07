# iphop on viruses
rule iphop_viruses:
    output: os.path.join(RESULTS_DIR, "viruses", "iphop_for_all_viruses", "Host_prediction_to_genus_m90.csv")
    input: 
        viruses = os.path.join(RESULTS_DIR, "viruses", "final_set_virus", "all_viruses_dereplicated.fna"),
        #db = rules.db_iphop.output,
        db = "/work/river/Databases/iphop_db/Jun_2025_pub_rw/db"
    log: os.path.join(RESULTS_DIR, "logs", "iphop_for_all_viruses.log")
    conda: os.path.join(ENV_DIR, "iphop.yaml")
    threads: config['iphop']['threads']    
    message: "Global host prediction for vMAGs"
    shell:
        """(date && 
        iphop predict --num_threads {threads} --fa_file {input.viruses} --db_dir {input.db} --out_dir $(dirname {output}) &&
        date) &> {log}"""
