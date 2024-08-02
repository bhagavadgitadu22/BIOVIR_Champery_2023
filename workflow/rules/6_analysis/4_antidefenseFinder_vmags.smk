# Annotation of viruses
rule db_pharokka:
    output: directory(os.path.join(RESULTS_DIR, "dbs", "pharokka_v1.4.0_databases"))
    log: os.path.join(RESULTS_DIR, "logs", "pharokka_db.log")
    conda: os.path.join(ENV_DIR, "pharokka.yaml")
    message: "Downloading the pharokka database"
    shell:
        """(date && 
        cd $(dirname {output}) &&
        wget "https://zenodo.org/record/8276347/files/pharokka_v1.4.0_databases.tar.gz" &&
        tar -xzf pharokka_v1.4.0_databases.tar.gz && 
        date) &> {log}"""

# protein annotation of all viruses
rule pharokka_vmags:
    output: os.path.join(RESULTS_DIR, "viruses", "pharokka_for_{completeness}_viruses", "prodigal-gv.faa")
    input: 
        viruses = os.path.join(RESULTS_DIR, "viruses", "final_set_virus", "{completeness}_viruses_dereplicated.fna"),,
        db = rules.db_pharokka.output
    log: os.path.join(RESULTS_DIR, "logs", "pharokka_for_{completeness}_viruses.log")
    conda: os.path.join(ENV_DIR, "pharokka.yaml")
    threads: config['pharokka']['threads']
    message: "Running pharokka on all vMAGs"
    shell:
        """(date && 
        pharokka.py -t {threads} --meta -d {input.db} -i {input.viruses} -o $(dirname {output}) && 
        date) &> {log}"""

# defenseFinder on viruses
# WARNING: Maybe I should ordered instead for --db-type
rule antiDefenseFinder_all_viruses:
    output: os.path.join(RESULTS_DIR, "viruses", "defenseFinder_for_{completeness}_viruses", "prodigal-gv_defense_finder_systems.tsv")
    input: 
        pharokka = os.path.join(RESULTS_DIR, "viruses", "pharokka_for_{completeness}_viruses", "prodigal-gv.faa"),
        update = rules.defenseFinder_update.output
    log: os.path.join(RESULTS_DIR, "logs", "defenseFinder_for_{completeness}_viruses.log")
    conda: os.path.join(ENV_DIR, "defensefinder.yaml")
    threads: config['defensefinder']['threads']    
    message: "Global defenseFinder for vMAGs"
    shell:
        """(date && 
        defense-finder run -w {threads} --preserve-raw --antidefensefinder -o $(dirname {output}) {input.pharokka} &&
        date) &> {log}"""
