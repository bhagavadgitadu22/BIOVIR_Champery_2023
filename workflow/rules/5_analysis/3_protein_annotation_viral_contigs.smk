# protein annotation of all viruses
rule pharokka:
    output:
	    gbk = os.path.join(RESULTS_DIR, "viruses", "final_set_virus", "pharokka", "pharokka.gbk"),
	    gff = os.path.join(RESULTS_DIR, "viruses", "final_set_virus", "pharokka", "pharokka.gff"),
	    faa = os.path.join(RESULTS_DIR, "viruses", "final_set_virus", "pharokka", "prodigal-gv.faa")
    input: 
        viruses = rules.fix_circular_viral_contigs.output.corrected,
        db = "/work/river/Databases/pharokka_db"
    log: os.path.join(RESULTS_DIR, "logs", "pharokka_viruses.log")
    conda: os.path.join(ENV_DIR, "pharokka.yaml")
    threads: config['pharokka']['threads']
    message: "Running pharokka on all viral contigs"
    shell:
        """(date && 
        pharokka.py -t {threads} --meta -d {input.db} -i {input.viruses} -o $(dirname {output.gbk}) && 
        date) &> {log}"""

# empathi on viral contigs
rule empathi_install:
    output: directory(os.path.join(RESULTS_DIR, "empathi_db"))
    conda: os.path.join(ENV_DIR, "empathi.yaml")
    log: os.path.join(RESULTS_DIR, "logs", "empathi_install.log")
    message: "Installing empathi"
    shell:
        """(date && 
        mkdir -p {output:q} &&
        GIT_LFS_SKIP_SMUDGE=1 git clone https://huggingface.co/AlexandreBoulay/empathi {output:q}/empathi &&
        git -C {output:q}/empathi lfs install --local &&
        git -C {output:q}/empathi lfs pull &&
        git -C {output:q}/empathi rev-parse HEAD > {output:q}/revision.txt &&
        python -m venv {output:q}/venv &&
        {output:q}/venv/bin/python -m pip install -r {output:q}/empathi/requirements.txt &&
        {output:q}/venv/bin/python -m pip check &&
        date) &> {log}"""

# GPU
rule empathi:
    output:
        os.path.join(RESULTS_DIR, "viruses", "final_set_virus", "empathi", "viruses", "predictions_viruses.csv")
    input: 
        pharokka = rules.pharokka.output.faa,
        installation = rules.empathi_install.output
    params:
        outdir = os.path.join(RESULTS_DIR, "viruses", "final_set_virus", "empathi")
    log: os.path.join(RESULTS_DIR, "logs", "empathi_viruses.log")
    conda: os.path.join(ENV_DIR, "empathi.yaml")
    threads: config['empathi']['threads']
    message: "Running empathi on all viral contigs"
    shell:
        """(date && 
        mkdir -p {params.outdir:q} &&
        {input.installation:q}/venv/bin/python \
            {input.installation:q}/empathi/src/empathi/empathi.py \
            {input.pharokka:q} viruses \
            --models_folder {input.installation:q}/empathi/models \
            --output_folder {params.outdir:q} \
            --threads {threads} --confidence 0.50 &&
        date) &> {log}"""

# defenseFinder on viruses
rule antiDefenseFinder_viruses:
    output: os.path.join(RESULTS_DIR, "viruses", "final_set_virus", "defenseFinder", "prodigal-gv_defense_finder_systems.tsv")
    input: 
        pharokka = rules.pharokka.output.faa,
        update = rules.defenseFinder_update.output
    log: os.path.join(RESULTS_DIR, "logs", "defenseFinder_viruses.log")
    conda: os.path.join(ENV_DIR, "defensefinder.yaml")
    threads: config['defensefinder_virus']['threads']    
    message: "Global defenseFinder for viral contigs"
    shell:
        """(date && 
        defense-finder run -w {threads} --preserve-raw --antidefensefinder -o $(dirname {output}) {input.pharokka} &&
        date) &> {log}"""

# checkAMG on viruses for metabolic genes
rule checkamg:
    output: os.path.join(RESULTS_DIR, "viruses", "final_set_virus", "checkamg", "final_results.tsv")
    input: 
        pharokka = rules.pharokka.output.faa,
        db = "/work/river/Databases/checkAMG_db/CheckAMG_db_v1_20260128"
    log: os.path.join(RESULTS_DIR, "logs", "checkamg_viruses.log")
    conda: os.path.join(ENV_DIR, "checkamg.yaml")
    threads: config['checkamg']['threads']    
    message: "Global checkAMG for viral contigs"
    shell:
        """(date && 
        checkamg annotate -t {threads} -p {input.pharokka} -d {input.db} -o $(dirname {output}) &&
        date) &> {log}"""
