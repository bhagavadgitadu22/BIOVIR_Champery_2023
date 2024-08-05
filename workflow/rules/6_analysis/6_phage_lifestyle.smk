# Preparation of Phabox
rule phabox_preparation:
    output: os.path.join(RESULTS_DIR, "viruses", "phabox_preparation.txt"))
    input: os.path.join(ENV_DIR, "PhaBOX")
    log: os.path.join(RESULTS_DIR, "logs", "phabox_preparation.log")
    conda: os.path.join(ENV_DIR, "PhaBOX/webserver.yml")
    message: "Preparing PhaBOX"
    shell:
        """(date && 
        cd {input} &&
        pip install gdown && 
        gdown  --id 1hjACPsIOqqcS5emGaduYvYrCzrIpt2_9 && 
        gdown  --id 1E94ii3Q0O8ZBm7UsyDT_n06YekNtfV20 && 
        unzip phagesuite_database.zip  > /dev/null && 
        unzip phagesuite_parameters.zip  > /dev/null && 
        touch {output} &&
        date) &> {log}"""

# Phatyp on viruses
rule phatyp_viruses:
    output: directory(os.path.join(RESULTS_DIR, "viruses", "phatyp_for_{completeness}_viruses/out")
    input: 
        viruses = os.path.join(RESULTS_DIR, "viruses", "final_set_virus", "{completeness}_viruses_dereplicated.fna"),
        phabox_txt = rules.phabox_preparation.output
        phabox_dir = rules.phabox_preparation.input
    log: os.path.join(RESULTS_DIR, "logs", "phatyp_for_{completeness}_viruses.log")
    conda: os.path.join(ENV_DIR, "PhaBOX/webserver.yml")
    threads: config['phatyp']['threads']    
    message: "Global host prediction for vMAGs"
    shell:
        """(date && 
        python PhaTYP_single.py --contigs {input.viruses} --threads {threads} --len 3000 --rootpth $(dirname {output}) --out $(basename {output}) --dbdir {input.phabox_dir}/database --parampth {input.phabox_dir}/parameters --scriptpth {input.phabox_dir}/scripts &&
        date) &> {log}"""
