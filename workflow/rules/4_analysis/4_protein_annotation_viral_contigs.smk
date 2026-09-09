# protein annotation of all viruses dereplicated
rule pharokka:
    output:
	    gbk = os.path.join(RESULTS_DIR, "viruses", "protein_annotation", "pharokka", "pharokka.gbk"),
	    gff = os.path.join(RESULTS_DIR, "viruses", "protein_annotation", "pharokka", "pharokka.gff"),
	    faa = os.path.join(RESULTS_DIR, "viruses", "protein_annotation", "pharokka", "prodigal-gv.faa")
    input: 
        viruses = rules.extract_dereplicated_circular_viral_contigs.output.circular_viruses,
        db = config["pharokka"]["database"]
    log: os.path.join(RESULTS_DIR, "logs", "pharokka_viruses.log")
    conda: os.path.join(ENV_DIR, "pharokka.yaml")
    threads: config['pharokka']['threads']
    message: "Running pharokka on all viral contigs"
    shell:
        """(date && 
        pharokka.py --force -t {threads} --meta --keep_raw_prodigal \
            -d {input.db} -i {input.viruses} -o $(dirname {output.gbk}) && 
        date) &> {log}"""

# empathi on viral contigs
rule empathi_install:
    output: directory(os.path.join(RESULTS_DIR, "empathi_db"))
    conda: os.path.join(ENV_DIR, "empathi.yaml")
    log: os.path.join(RESULTS_DIR, "logs", "empathi_install.log")
    params:
        revision=config["empathi"]["revision"]
    message: "Installing empathi"
    shell:
        """(date && 
        mkdir -p {output:q} &&
        GIT_LFS_SKIP_SMUDGE=1 git clone https://huggingface.co/AlexandreBoulay/empathi {output:q}/empathi &&
        git -C {output:q}/empathi lfs install --local &&
        git -C {output:q}/empathi checkout --detach {params.revision:q} &&
        git -C {output:q}/empathi lfs pull &&
        git -C {output:q}/empathi rev-parse HEAD > {output:q}/revision.txt &&
        python -m venv {output:q}/venv &&
        {output:q}/venv/bin/python -m pip install -r {output:q}/empathi/requirements.txt &&
        {output:q}/venv/bin/python -m pip check &&
        date) &> {log}"""

# GPU
rule empathi:
    output:
        os.path.join(RESULTS_DIR, "viruses", "protein_annotation", "empathi", "viruses", "predictions_viruses.csv")
    input: 
        pharokka = rules.pharokka.output.faa,
        installation = rules.empathi_install.output
    params:
        outdir = os.path.join(RESULTS_DIR, "viruses", "protein_annotation", "empathi")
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
    output:
        systems=os.path.join(RESULTS_DIR, "viruses", "protein_annotation", "defenseFinder", "prodigal-gv_defense_finder_systems.tsv"),
        genes=os.path.join(RESULTS_DIR, "viruses", "protein_annotation", "defenseFinder", "prodigal-gv_defense_finder_genes.tsv")
    input: 
        pharokka = rules.pharokka.output.faa,
        update = rules.defenseFinder_update.output
    log: os.path.join(RESULTS_DIR, "logs", "defenseFinder_viruses.log")
    conda: os.path.join(ENV_DIR, "defensefinder.yaml")
    threads: config['defensefinder_virus']['threads']    
    message: "Global defenseFinder for viral contigs"
    shell:
        """(date && 
        defense-finder run -w {threads} --preserve-raw --antidefensefinder -o $(dirname {output.systems:q}) {input.pharokka:q} &&
        date) &> {log}"""

# checkAMG on viruses for metabolic genes
rule checkamg:
    output: os.path.join(RESULTS_DIR, "viruses", "protein_annotation", "checkamg", "final_results.tsv")
    input: 
        pharokka = rules.pharokka.output.faa,
        db = config["checkamg"]["database"]
    log: os.path.join(RESULTS_DIR, "logs", "checkamg_viruses.log")
    conda: os.path.join(ENV_DIR, "checkamg.yaml")
    threads: config['checkamg']['threads']    
    message: "Global checkAMG for viral contigs"
    shell:
        """(date && 
        checkamg annotate -t {threads} -p {input.pharokka} -d {input.db} -o $(dirname {output}) &&
        date) &> {log}"""

# preparing theBIGbam annotation file
rule reformat_empathi_results:
    output:
        table=os.path.join(RESULTS_DIR, "viruses", "protein_annotation", "empathi", "viruses", "predictions_viruses_reformatted.csv")
    input: rules.empathi.output
    log: os.path.join(RESULTS_DIR, "logs", "reformat_empathi_results.log")
    message: "Reformatting empathi results"
    shell:
        """(date &&
        python scripts/reformat_feature_annotations.py --input {input:q} --output {output.table:q} &&
        date) &> {log}"""

rule reformat_checkamg_results:
    output:
        table=os.path.join(RESULTS_DIR, "viruses", "protein_annotation", "checkamg", "final_results_reformatted.csv")
    input: rules.checkamg.output
    log: os.path.join(RESULTS_DIR, "logs", "reformat_checkamg_results.log")
    message: "Reformatting CheckAMG results for GFF enrichment"
    shell:
        """(date &&
        python scripts/reformat_feature_annotations.py --input {input:q} --output {output.table:q} &&
        date) &> {log}"""

rule reformat_antidefence_results:
    output:
        table=os.path.join(RESULTS_DIR, "viruses", "protein_annotation", "defenseFinder", "prodigal-gv_defense_finder_genes_reformatted.csv")
    input: rules.antiDefenseFinder_viruses.output.genes
    log: os.path.join(RESULTS_DIR, "logs", "reformat_antidefensefinder_viruses.log")
    message: "Reformatting antiDefenseFinder gene results for GFF enrichment"
    shell:
        """(date &&
        python scripts/reformat_feature_annotations.py --input {input:q} \
            --id-column hit_id --output {output.table:q} &&
        date) &> {log}"""

# thebigbam add-contig-annotations rules
rule pharokka_with_empathi:
    output: os.path.join(RESULTS_DIR, "viruses", "protein_annotation", "annotations_on_viruses_enriched", "pharokka_with_empathi.gff")
    input:
        pharokka = rules.pharokka.output.gff,
        empathi = rules.reformat_empathi_results.output.table
    conda: os.path.join(ENV_DIR, "thebigbam.yaml")
    log: os.path.join(RESULTS_DIR, "logs", "pharokka_with_empathi.log")
    message: "Adding Empathi predictions to Pharokka annotations"
    shell:
        """(date && 
        thebigbam add-contig-annotations -g {input.pharokka} --csv {input.empathi} \
            --match-by feature_type,locus_tag --prefix empathi --keep-multiple -o {output} &&
        date) &> {log}"""

rule pharokka_with_checkamg:
    output: os.path.join(RESULTS_DIR, "viruses", "protein_annotation", "annotations_on_viruses_enriched", "pharokka_with_empathi_checkamg.gff")
    input:
        gff = rules.pharokka_with_empathi.output,
        checkamg = rules.reformat_checkamg_results.output.table
    conda: os.path.join(ENV_DIR, "thebigbam.yaml")
    log: os.path.join(RESULTS_DIR, "logs", "pharokka_with_checkamg.log")
    message: "Adding CheckAMG predictions to enriched Pharokka annotations"
    shell:
        """(date && 
        thebigbam add-contig-annotations -g {input.gff} --csv {input.checkamg} \
            --match-by feature_type,locus_tag --prefix checkamg --keep-multiple -o {output} &&
        date) &> {log}"""

rule combined_viral_annotations:
    output: os.path.join(RESULTS_DIR, "viruses", "protein_annotation", "annotations_on_viruses_enriched", "viral_annotations_enriched.gff")
    input:
        gff=rules.pharokka_with_checkamg.output,
        antidefense=rules.reformat_antidefence_results.output.table
    conda: os.path.join(ENV_DIR, "thebigbam.yaml")
    log: os.path.join(RESULTS_DIR, "logs", "combined_viral_annotations.log")
    message: "Adding antiDefenseFinder predictions to enriched viral annotations"
    shell:
        """(date &&
        thebigbam add-contig-annotations -g {input.gff} --csv {input.antidefense} \
            --match-by feature_type,locus_tag --prefix antidefensefinder --keep-multiple -o {output} &&
        date) &> {log}"""
