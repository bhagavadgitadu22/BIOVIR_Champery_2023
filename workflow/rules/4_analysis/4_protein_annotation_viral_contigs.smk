# protein annotation of all viruses dereplicated
rule pharokka:
    input: 
        viruses = rules.extract_dereplicated_circular_viral_contigs.output.circular_viruses,
        db = config["pharokka"]["database"]
    output:
        gbk = os.path.join(RESULTS_DIR, "viruses", "protein_annotation", "pharokka", "pharokka.gbk"),
        gff = os.path.join(RESULTS_DIR, "viruses", "protein_annotation", "pharokka", "pharokka.gff"),
        faa = os.path.join(RESULTS_DIR, "viruses", "protein_annotation", "pharokka", "prodigal-gv.faa"),
        faa_raw = os.path.join(RESULTS_DIR, "viruses", "protein_annotation", "pharokka", "prodigal-gv_raw.faa")
    log: os.path.join(RESULTS_DIR, "logs", "pharokka_viruses.log")
    conda: os.path.join(ENV_DIR, "pharokka.yaml")
    threads: config['pharokka']['threads']
    message: "Running pharokka on all viral contigs"
    shell:
        """(date && 
        pharokka.py --force -t {threads} --meta --keep_raw_prodigal -d {input.db} -i {input.viruses} -o $(dirname {output.gbk}) && 
        date) &> {log}"""

# empathi on viral contigs
rule empathi_install:
    output: directory(os.path.join(RESULTS_DIR, "software", "empathi"))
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
        {output:q}/venv/bin/python -m pip install --no-cache-dir -r {output:q}/empathi/requirements.txt &&
        {output:q}/venv/bin/python -m pip install --no-cache-dir --upgrade \
            torch==2.7.1 --index-url https://download.pytorch.org/whl/cu128 &&
        {output:q}/venv/bin/python -m pip check &&
        date) &> {log}"""

# GPU
rule empathi:
    input: 
        pharokka = rules.pharokka.output.faa,
        installation = rules.empathi_install.output
    output: os.path.join(RESULTS_DIR, "viruses", "protein_annotation", "empathi", "viruses", "predictions_viruses.csv")
    params:
        outdir = os.path.join(RESULTS_DIR, "viruses", "protein_annotation", "empathi")
    log: os.path.join(RESULTS_DIR, "logs", "empathi_viruses.log")
    conda: os.path.join(ENV_DIR, "empathi.yaml")
    threads: config['empathi']['threads']
    message: "Running empathi on all viral contigs"
    shell:
        """(date && 
        mkdir -p {params.outdir:q} &&
        {input.installation:q}/venv/bin/python {input.installation:q}/empathi/src/empathi/empathi.py {input.pharokka:q} viruses \
            --models_folder {input.installation:q}/empathi/models --output_folder {params.outdir:q} --threads {threads} --confidence 0.50 &&
        date) &> {log}"""

# Sublyme for viral contigs
# GPU
rule sublyme:
    input:
        pharokka = rules.pharokka.output.faa
    output: os.path.join(RESULTS_DIR, "viruses", "protein_annotation", "sublyme", "sublyme_predictions.csv")
    params:
        outdir = os.path.join(RESULTS_DIR, "viruses", "protein_annotation", "sublyme")
    log: os.path.join(RESULTS_DIR, "logs", "sublyme_viruses.log")
    conda: os.path.join(ENV_DIR, "sublyme.yaml")
    threads: config['empathi']['threads']
    message: "Running sublyme on all viral contigs"
    shell:
        """(date &&
        mkdir -p {params.outdir:q} &&
        sublyme {input.pharokka:q} --output_folder {params.outdir:q} --threads {threads} &&
        date) &> {log:q}"""

rule combine_empathi_with_sublyme:
    input:
        empathi=rules.empathi.output,
        sublyme=rules.sublyme.output
    output: os.path.join(RESULTS_DIR, "viruses", "protein_annotation", "empathi", "viruses", "predictions_viruses_with_sublyme.csv")
    log: os.path.join(RESULTS_DIR, "logs", "combine_empathi_with_sublyme.log")
    params:
        converter=srcdir("../../scripts/combine_empathi_with_sublyme.py")
    message: "Combining Empathi and Sublyme predictions"
    shell:
        """(date &&
        python {params.converter:q} --empathi {input.empathi:q} --sublyme {input.sublyme:q} --output {output:q} &&
        date) > {log:q} 2>&1"""

# Install CheckAMG from source because it is not available from Bioconda.
rule checkamg_install:
    output:
        executable=os.path.join(RESULTS_DIR, "software", "checkamg", "venv", "bin", "checkamg")
    params:
        prefix=os.path.join(RESULTS_DIR, "software", "checkamg"),
        repository=config["checkamg"]["repository"],
        revision=config["checkamg"]["revision"]
    conda: os.path.join(ENV_DIR, "checkamg.yaml")
    log: os.path.join(RESULTS_DIR, "logs", "checkamg_install.log")
    message: "Installing pinned CheckAMG"
    shell:
        """
        (date &&
        export LD_LIBRARY_PATH="$CONDA_PREFIX/lib${{LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}}" &&
        python -c "import sqlite3" &&
        mkdir -p {params.prefix:q} &&
        if [ ! -e {params.prefix:q}/source ]; then
            git clone {params.repository:q} {params.prefix:q}/source
        elif [ ! -e {params.prefix:q}/source/.git ]; then
            echo "CheckAMG source directory exists but is not a Git checkout: "{params.prefix:q}/source >&2
            exit 1
        fi &&
        git -C {params.prefix:q}/source checkout --detach {params.revision:q} &&
        python -m venv {params.prefix:q}/venv &&
        {params.prefix:q}/venv/bin/python -m pip install --upgrade pip setuptools wheel packaging uv &&
        {params.prefix:q}/venv/bin/uv pip install --python {params.prefix:q}/venv/bin/python torch==2.8.0 --index-url https://download.pytorch.org/whl/cpu &&
        {params.prefix:q}/venv/bin/uv pip install --python {params.prefix:q}/venv/bin/python torch_geometric &&
        ({params.prefix:q}/venv/bin/uv cache clean torch_scatter || true) &&
        {params.prefix:q}/venv/bin/uv pip install --python {params.prefix:q}/venv/bin/python torch_scatter --no-build-isolation --no-binary torch_scatter --refresh &&
        {params.prefix:q}/venv/bin/uv pip install --python {params.prefix:q}/venv/bin/python faiss-cpu &&
        {params.prefix:q}/venv/bin/uv pip install --python {params.prefix:q}/venv/bin/python {params.prefix:q}/source &&
        {params.prefix:q}/venv/bin/python -c "import sqlite3; import torch_scatter" &&
        {output.executable:q} --version &&
        date) &> {log:q}
        """

# checkAMG on viruses for metabolic genes
rule checkamg:
    input:
        pharokka = rules.pharokka.output.faa_raw,
        db = config["checkamg"]["database"],
        executable = rules.checkamg_install.output.executable
    output: os.path.join(RESULTS_DIR, "viruses", "protein_annotation", "checkamg", "results", "final_results.tsv")
    log: os.path.join(RESULTS_DIR, "logs", "checkamg_viruses.log")
    conda: os.path.join(ENV_DIR, "checkamg.yaml")
    threads: config['checkamg']['threads']    
    message: "Global checkAMG for viral contigs"
    shell:
        """(date && 
        export LD_LIBRARY_PATH="$CONDA_PREFIX/lib${{LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}}" &&
        export PATH="$(dirname {input.executable:q}):$PATH" &&
        {input.executable:q} annotate -t {threads} --input-type prot -p {input.pharokka:q} -d {input.db:q} -o $(dirname {output:q}) &&
        date) &> {log}"""

# defenseFinder on viral contigs
# Split the viral proteome into balanced non-empty shards for DefenseFinder.
checkpoint split_viral_proteins_for_antidefense:
    input:
        proteins=rules.pharokka.output.faa
    output:
        shards=directory(os.path.join(RESULTS_DIR, "viruses", "protein_annotation", "defenseFinder_shards", "proteins"))
    params:
        shard_count=config["defensefinder_virus"]["shards"]
    conda: os.path.join(ENV_DIR, "defensefinder.yaml")
    message: "Splitting the viral proteome into up to 100 balanced DefenseFinder shards"
    script:
        "../../scripts/split_fasta_shards.py"

def antidefense_shard_ids(wildcards):
    shard_dir = checkpoints.split_viral_proteins_for_antidefense.get().output.shards
    with open(os.path.join(shard_dir, "manifest.tsv")) as handle:
        next(handle)
        return [line.rstrip("\n").split("\t", 1)[0] for line in handle if line.strip()]

def antidefense_shard_input(wildcards):
    shard_dir = checkpoints.split_viral_proteins_for_antidefense.get().output.shards
    return os.path.join(shard_dir, f"{wildcards.chunk}.faa")

def antidefense_shard_outputs(kind):
    def resolve(wildcards):
        return expand(
            os.path.join(RESULTS_DIR, "viruses", "protein_annotation", "defenseFinder_shards", "results", "{chunk}", f"{{chunk}}_defense_finder_{kind}.tsv"),
            chunk=antidefense_shard_ids(wildcards),
        )
    return resolve

rule antiDefenseFinder_virus_shard:
    input:
        proteins=antidefense_shard_input,
        update=rules.defenseFinder_update.output
    output:
        systems=temp(os.path.join(RESULTS_DIR, "viruses", "protein_annotation", "defenseFinder_shards", "results", "{chunk}", "{chunk}_defense_finder_systems.tsv")),
        genes=temp(os.path.join(RESULTS_DIR, "viruses", "protein_annotation", "defenseFinder_shards", "results", "{chunk}", "{chunk}_defense_finder_genes.tsv"))
    log: os.path.join(RESULTS_DIR, "logs", "defenseFinder_viruses", "{chunk}.log")
    conda: os.path.join(ENV_DIR, "defensefinder.yaml")
    threads: config['defensefinder_virus']['threads']
    message: "Running DefenseFinder on viral protein shard {wildcards.chunk}"
    shell:
        """
        (date &&
        defense-finder run -w {threads} --preserve-raw --antidefensefinder \
            -o $(dirname {output.systems:q}) {input.proteins:q} &&
        date) &> {log:q}
        """

rule antiDefenseFinder_viruses:
    input:
        systems=antidefense_shard_outputs("systems"),
        genes=antidefense_shard_outputs("genes")
    output:
        systems=os.path.join(RESULTS_DIR, "viruses", "protein_annotation", "defenseFinder", "prodigal-gv_defense_finder_systems.tsv"),
        genes=os.path.join(RESULTS_DIR, "viruses", "protein_annotation", "defenseFinder", "prodigal-gv_defense_finder_genes.tsv")
    message: "Validating and combining viral DefenseFinder shard results"
    script:
        "../../scripts/combine_defensefinder_shards.py"

# preparing theBIGbam annotation file
rule reformat_empathi_results:
    input: rules.combine_empathi_with_sublyme.output
    output: os.path.join(RESULTS_DIR, "viruses", "protein_annotation", "empathi", "viruses", "predictions_viruses_reformatted.csv")
    log: os.path.join(RESULTS_DIR, "logs", "reformat_empathi_results.log")
    message: "Reformatting empathi results"
    params:
        converter=srcdir("../../scripts/reformat_feature_annotations.py")
    shell:
        """(date &&
        python {params.converter:q} --input {input:q} --output {output:q} &&
        date) 2>&1 | tee {log:q}"""

rule reformat_checkamg_results:
    input:
        annotations=rules.checkamg.output,
        proteins=rules.pharokka.output.faa
    output: os.path.join(RESULTS_DIR, "viruses", "protein_annotation", "checkamg", "results", "final_results_reformatted.csv")
    log: os.path.join(RESULTS_DIR, "logs", "reformat_checkamg_results.log")
    message: "Reformatting CheckAMG results for GFF enrichment"
    params:
        converter=srcdir("../../scripts/reformat_feature_annotations.py")
    shell:
        """(date &&
        python {params.converter:q} --input {input.annotations:q} --output {output:q} \
            --checkamg-pharokka-fasta {input.proteins:q} &&
        date) 2>&1 | tee {log:q}"""

rule reformat_antidefence_results:
    # Use file-based dependency inference here: an explicit rule reference makes
    # Snakemake 7 cluster workers traverse the checkpoint merge even when its
    # outputs exist and the temporary shards have already been removed.
    input: str(rules.antiDefenseFinder_viruses.output.genes)
    output: os.path.join(RESULTS_DIR, "viruses", "protein_annotation", "defenseFinder", "prodigal-gv_defense_finder_genes_reformatted.csv")
    log: os.path.join(RESULTS_DIR, "logs", "reformat_antidefensefinder_viruses.log")
    message: "Reformatting antiDefenseFinder gene results for GFF enrichment"
    params:
        converter=srcdir("../../scripts/reformat_feature_annotations.py")
    shell:
        """(date &&
        python {params.converter:q} --input {input:q} --id-column hit_id --output {output:q} &&
        date) 2>&1 | tee {log:q}"""

# thebigbam add-contig-annotations rules
rule pharokka_with_empathi:
    input:
        pharokka = rules.pharokka.output.gff,
        empathi = rules.reformat_empathi_results.output
    output: os.path.join(RESULTS_DIR, "viruses", "protein_annotation", "annotations_on_viruses_enriched", "pharokka_with_empathi.gff")
    conda: os.path.join(ENV_DIR, "thebigbam.yaml")
    threads: config['thebigbam_mapping']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "pharokka_with_empathi.log")
    message: "Adding Empathi predictions to Pharokka annotations"
    shell:
        """(date && 
        thebigbam add-contig-annotations -g {input.pharokka} --csv {input.empathi} \
            --match-by feature_type,locus_tag --prefix empathi_ --keep-multiple -o {output} &&
        date) &> {log}"""

rule pharokka_with_checkamg:
    input:
        gff = rules.pharokka_with_empathi.output,
        checkamg = rules.reformat_checkamg_results.output
    output: os.path.join(RESULTS_DIR, "viruses", "protein_annotation", "annotations_on_viruses_enriched", "pharokka_with_empathi_checkamg.gff")
    conda: os.path.join(ENV_DIR, "thebigbam.yaml")
    threads: config['thebigbam_mapping']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "pharokka_with_checkamg.log")
    message: "Adding CheckAMG predictions to enriched Pharokka annotations"
    shell:
        """(date && 
        thebigbam add-contig-annotations -g {input.gff} --csv {input.checkamg} \
            --match-by feature_type,locus_tag --prefix checkamg_ --keep-multiple -o {output} &&
        date) &> {log}"""

rule combined_viral_annotations:
    input:
        gff=rules.pharokka_with_checkamg.output,
        antidefense=rules.reformat_antidefence_results.output
    output: os.path.join(RESULTS_DIR, "viruses", "protein_annotation", "annotations_on_viruses_enriched", "viral_annotations_enriched.gff")
    conda: os.path.join(ENV_DIR, "thebigbam.yaml")
    threads: config['thebigbam_mapping']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "combined_viral_annotations.log")
    message: "Adding antiDefenseFinder predictions to enriched viral annotations"
    shell:
        """(date &&
        thebigbam add-contig-annotations -g {input.gff} --csv {input.antidefense} \
            --match-by feature_type,locus_tag --prefix antidefensefinder_ --keep-multiple -o {output} &&
        date) &> {log}"""
