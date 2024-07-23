# Annotation of each MAG
rule db_pharokka:
    output: os.path.join(RESULTS_DIR, "dbs", "pharokka")
    log: os.path.join(RESULTS_DIR, "logs", "pharokka_db.log")
    conda: os.path.join(ENV_DIR, "pharokka.yaml")
    message: "Downloading the pharokka database"
    shell:
        """
        (date && python install_databases.py -o {output} && date) &> {log}
        """

# protein annotation of all vMAGS
rule pharokka_vmags:
    output: os.path.join(RESULTS_DIR, "viruses", "pharokka", "phanotate.faa")
    input: 
        vmags = rules.viruses_dereplicated.output.fna_viruses_derep,
        db = rules.db_pharokka.output
    log: os.path.join(RESULTS_DIR, "logs", "pharokka.log")
    conda: os.path.join(ENV_DIR, "pharokka.yaml")
    threads: config['pharokka']['threads']
    message: "Running pharokka on all vMAGs"
    shell:
        """(date && 
        pharokka.py -t {threads} --meta -d {input.db} -i {input.vmags} -o $(basename {output}) && 
        date) &> {log}"""

# defenseFinder on vMAGs
# WARNING: Maybe I should ordered instead for --db-type
rule antiDefenseFinder_all_vmags:
    output: os.path.join(RESULTS_DIR, "viruses", "defenseFinder", "all_vMAGs_defenseFinder.csv")
    input: 
        pharokka = rules.pharokka_vmags.output,
        update = rules.defenseFinder_update.output
    log: os.path.join(RESULTS_DIR, "logs", "vmags_defenseFinder.log")
    conda: os.path.join(ENV_DIR, "defensefinder.yaml")
    threads: config['defensefinder']['threads']    
    message: "Global defenseFinder for vMAGs"
    shell:
        """(date && 
        defense-finder run -w {threads} --dbtype gembase --preserve-raw --antidefensefinder -o $(dirname {output}) {input.pharokka} 
        && date) &> {log}"""
