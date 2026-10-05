# for host prediction first we need to prepare iphop database
rule denovo_gtdbtk_bacteria:
    input:
        bins = rules.final_prokaryotic_mag_datasets.output.representatives,
        db = config["gtdbtk"]["database"]
    output:
        gtdbtk_decorated = os.path.join(RESULTS_DIR, "iphop_preparation", "denovo_gtdbtk_bacteria", "infer", "gtdbtk.bac120.decorated.tree"),
        table = os.path.join(RESULTS_DIR, "iphop_preparation", "denovo_gtdbtk_bacteria", "infer", "gtdbtk.bac120.decorated.tree-table"),
        taxonomy = os.path.join(RESULTS_DIR, "iphop_preparation", "denovo_gtdbtk_bacteria", "infer", "gtdbtk.bac120.decorated.tree-taxonomy")
    log: os.path.join(RESULTS_DIR, "logs/infer_gtdbtk_bacteria.log")
    conda: os.path.join(ENV_DIR, "binning_gtdbtk.yaml")
    threads: config["gtdbtk"]["threads"]
    shell:
        """
        (date && export GTDBTK_DATA_PATH={input.db} &&
        gtdbtk de_novo_wf --genome_dir {input.bins} --bacteria --outgroup_taxon p__Patescibacteriota \
            --out_dir $(dirname $(dirname {output.gtdbtk_decorated})) --cpus {threads} --force --extension fa &&
        date) &> {log}
        """

rule denovo_gtdbtk_archaea:
    input:
        bins = rules.final_prokaryotic_mag_datasets.output.representatives,
        db = config["gtdbtk"]["database"]
    output:
        gtdbtk_decorated = os.path.join(RESULTS_DIR, "iphop_preparation", "denovo_gtdbtk_archaea", "infer", "gtdbtk.ar53.decorated.tree"),
        table = os.path.join(RESULTS_DIR, "iphop_preparation", "denovo_gtdbtk_archaea", "infer", "gtdbtk.ar53.decorated.tree-table"),
        taxonomy = os.path.join(RESULTS_DIR, "iphop_preparation", "denovo_gtdbtk_archaea", "infer", "gtdbtk.ar53.decorated.tree-taxonomy")
    log: os.path.join(RESULTS_DIR, "logs/infer_gtdbtk_archaea.log")
    conda: os.path.join(ENV_DIR, "binning_gtdbtk.yaml")
    threads: config["gtdbtk"]["threads"]
    shell:
        """
        (date && export GTDBTK_DATA_PATH={input.db} &&
        gtdbtk de_novo_wf --genome_dir {input.bins} --archaea --outgroup_taxon p__Altiarchaeota \
            --out_dir $(dirname $(dirname {output.gtdbtk_decorated})) --cpus {threads} --force --extension fa &&
        date) &> {log}
        """

rule combine_denovo_gtdbtk:
    input:
        bacteria_decorated = rules.denovo_gtdbtk_bacteria.output.gtdbtk_decorated,
        archaea_decorated = rules.denovo_gtdbtk_archaea.output.gtdbtk_decorated,
        bacteria_table = rules.denovo_gtdbtk_bacteria.output.table,
        bacteria_taxonomy = rules.denovo_gtdbtk_bacteria.output.taxonomy,
        archaea_table = rules.denovo_gtdbtk_archaea.output.table,
        archaea_taxonomy = rules.denovo_gtdbtk_archaea.output.taxonomy
    output:
        gtdbtk_dir = directory(os.path.join(RESULTS_DIR, "iphop_preparation", "combined_denovo_gtdbtk"))
    log: os.path.join(RESULTS_DIR, "logs/combine_denovo_gtdbtk.log")
    shell:
        """(date && 
        # iPHoP searches for decorated taxonomy files under gtdb_dir/infer.
        mkdir -p {output.gtdbtk_dir}/infer &&
        cp {input.bacteria_decorated} {output.gtdbtk_dir}/infer/gtdbtk.bac120.decorated.tree &&
        cp {input.bacteria_table} {output.gtdbtk_dir}/infer/gtdbtk.bac120.decorated.tree-table &&
        cp {input.bacteria_taxonomy} {output.gtdbtk_dir}/infer/gtdbtk.bac120.decorated.tree-taxonomy &&
        cp {input.archaea_decorated} {output.gtdbtk_dir}/infer/gtdbtk.ar53.decorated.tree &&
        cp {input.archaea_table} {output.gtdbtk_dir}/infer/gtdbtk.ar53.decorated.tree-table &&
        cp {input.archaea_taxonomy} {output.gtdbtk_dir}/infer/gtdbtk.ar53.decorated.tree-taxonomy &&
        date) &> {log}"""

rule create_iphop_db:
    input:
        bins = rules.final_prokaryotic_mag_datasets.output.representatives,
        gtdbtk = rules.combine_denovo_gtdbtk.output.gtdbtk_dir,
        db = config["iphop"]["database"]
    output:
        directory(os.path.join(RESULTS_DIR, "iphop_preparation", "iphop_db_with_custom_mags"))
    log: os.path.join(RESULTS_DIR, "logs/create_iphop_db.log")
    conda: os.path.join(ENV_DIR, "iphop.yaml")
    threads: config['iphop']['threads']    
    message: "Creating iphop database with custom MAGs"
    shell:
        """(date &&
        # iPHoP reads every file in fna_dir, including Snakemake's directory timestamp.
        bins_dir=$(mktemp -d) &&
        trap 'rm -rf "$bins_dir"' EXIT &&
        cp {input.bins:q}/*.fa "$bins_dir/" &&
        iphop add_to_db --num_threads {threads} --fna_dir "$bins_dir" --gtdb_dir {input.gtdbtk:q} --out_dir {output:q} --db_dir {input.db:q} &&
        date) &> {log:q}"""

# iphop on viruses
# remove / from contig names
rule fix_header_circular_viruses:
    output: os.path.join(RESULTS_DIR, "viruses", "final_set_virus", "all_viruses_dereplicated_fixed.fa")
    input: rules.extract_dereplicated_circular_viral_contigs.output.circular_viruses
    log: os.path.join(RESULTS_DIR, "logs", "fix_header_viruses.log")
    shell:
        """(date && 
        sed 's/\//_/' {input} > {output} &&
        date) &> {log}"""

checkpoint split_viruses_for_iphop:
    input:
        viruses=rules.fix_header_circular_viruses.output
    output:
        shards=directory(os.path.join(RESULTS_DIR, "iphop", "shards", "fasta"))
    params:
        shard_count=config["iphop"]["shards"]
    conda: os.path.join(ENV_DIR, "iphop.yaml")
    message: "Splitting viral sequences into up to 100 balanced iPHoP shards"
    script:
        "../../scripts/split_iphop_shards.py"

def iphop_shard_ids(wildcards):
    shard_dir = checkpoints.split_viruses_for_iphop.get().output.shards
    with open(os.path.join(shard_dir, "manifest.tsv")) as handle:
        next(handle)
        return [line.rstrip("\n").split("\t", 1)[0] for line in handle if line.strip()]

def iphop_shard_input(wildcards):
    shard_dir = checkpoints.split_viruses_for_iphop.get().output.shards
    return os.path.join(shard_dir, f"{wildcards.chunk}.fa")

def iphop_shard_outputs(level):
    def resolve(wildcards):
        return expand(
            os.path.join(RESULTS_DIR, "iphop", "shards", "results", "{chunk}", f"Host_prediction_to_{level}_m90.csv"),
            chunk=iphop_shard_ids(wildcards),
        )
    return resolve

rule iphop_prediction_per_shard:
    input:
        viruses=iphop_shard_input,
        db=rules.create_iphop_db.output
    output:
        genus=temp(os.path.join(RESULTS_DIR, "iphop", "shards", "results", "{chunk}", "Host_prediction_to_genus_m90.csv")),
        genome=temp(os.path.join(RESULTS_DIR, "iphop", "shards", "results", "{chunk}", "Host_prediction_to_genome_m90.csv"))
    log: os.path.join(RESULTS_DIR, "logs", "iphop_shards", "{chunk}.log")
    conda: os.path.join(ENV_DIR, "iphop.yaml")
    threads: config['iphop']['threads']
    message: "Running iPHoP on viral shard {wildcards.chunk}"
    shell:
        """(date &&
        iphop predict --num_threads {threads} --fa_file {input.viruses:q} --db_dir {input.db:q} --out_dir $(dirname {output.genus:q}) &&
        date) &> {log:q}"""

rule iphop_prediction:
    input:
        genus=iphop_shard_outputs("genus"),
        genome=iphop_shard_outputs("genome")
    output:
        genus=os.path.join(RESULTS_DIR, "iphop", "Host_prediction_to_genus_m90.csv"),
        genome=os.path.join(RESULTS_DIR, "iphop", "Host_prediction_to_genome_m90.csv")
    message: "Validating and combining iPHoP shard predictions"
    script:
        "../../scripts/combine_iphop_shards.py"

# prediction for NCDLV viral contigs
rule gianthost_install:
    output:
        installation = directory(os.path.join(RESULTS_DIR, "software", "gianthost"))
    params:
        prefix = os.path.abspath(os.path.join(RESULTS_DIR, "software", "gianthost", "env"))
    log: os.path.join(RESULTS_DIR, "logs", "gianthost_install.log")
    message: "Installing GiantHost from GitHub"
    shell:
        """(date &&
        mkdir -p {output.installation:q} &&
        git clone https://github.com/FuchuanQu/GiantHost.git {output.installation:q}/GiantHost &&
        mamba env create -y --prefix {params.prefix:q} -f {output.installation:q}/GiantHost/environment.yml &&
        mamba run --prefix {params.prefix:q} python -m pip install -e {output.installation:q}/GiantHost &&
        mamba run --prefix {params.prefix:q} gianthost --help &&
        date) &> {log:q}"""

rule gianthost:
    input: 
        viruses = rules.fix_header_circular_viruses.output,
        installation = rules.gianthost_install.output.installation
    output: os.path.join(RESULTS_DIR, "gianthost", "predictions.csv"),
    log: os.path.join(RESULTS_DIR, "logs", "gianthost_for_NCDLV_viruses.log")
    params:
        db = config["gianthost"]["database"],
        prefix = os.path.abspath(os.path.join(RESULTS_DIR, "software", "gianthost", "env")),
        midfolder = os.path.join(RESULTS_DIR, "gianthost", "tmp"),
        device = config["gianthost"]["device"]
    threads: config['gianthost']['threads']    
    message: "Global host prediction for NCDLV viral contigs"
    shell:
        """(date && 
        mkdir -p {params.midfolder:q} &&
        mamba run --prefix {params.prefix:q} gianthost --threads {threads} --input-type contig --input {input.viruses:q} --midfolder {params.midfolder:q} --db {params.db:q} --output {output:q} --device {params.device:q} &&
        date) &> {log:q}"""
