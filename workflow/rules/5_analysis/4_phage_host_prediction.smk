# for host prediction first we need to prepare iphop database
rule denovo_gtdbtk_bacteria:
    output:
        gtdbtk_decorated = os.path.join(RESULTS_DIR, "bins/denovo_gtdbtk_bacteria/infer/gtdbtk.decorated.tree")
    input:
        bins = rules.final_mag_datasets.output.representatives,
        db = "/work/river/Databases/GTDBTk/release232/"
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
    output:
        gtdbtk_decorated = os.path.join(RESULTS_DIR, "bins/denovo_gtdbtk_archaea/infer/gtdbtk.decorated.tree")
    input:
        bins = rules.final_mag_datasets.output.representatives,
        db = "/work/river/Databases/GTDBTk/release232/"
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
    output:
        gtdbtk_dir = directory(os.path.join(RESULTS_DIR, "bins/combined_denovo_gtdbtk"))
    input:
        bacteria_decorated = os.path.join(RESULTS_DIR, "bins/denovo_gtdbtk_bacteria/gtdbtk.bac120.decorated.tree"),
        archaea_decorated = os.path.join(RESULTS_DIR, "bins/denovo_gtdbtk_archaea/gtdbtk.ar53.decorated.tree")
    log: os.path.join(RESULTS_DIR, "logs/combine_denovo_gtdbtk.log")
    shell:
        """(date && 
        mkdir -p {output} &&
        cp {input.bacteria_decorated} {output.gtdbtk_dir}/gtdbtk.bac120.decorated.tree &&
        cp {input.bacteria_decorated}-table {output.gtdbtk_dir}/gtdbtk.bac120.decorated.tree-table &&
        cp {input.bacteria_decorated}-taxonomy {output.gtdbtk_dir}/gtdbtk.bac120.decorated.tree-taxonomy &&
        cp {input.archaea_decorated} {output.gtdbtk_dir}/gtdbtk.ar53.decorated.tree &&
        cp {input.archaea_decorated}-table {output.gtdbtk_dir}/gtdbtk.ar53.decorated.tree-table &&
        cp {input.archaea_decorated}-taxonomy {output.gtdbtk_dir}/gtdbtk.ar53.decorated.tree-taxonomy &&
        date) &> {log}"""

rule create_iphop_db:
    output:
        directory(os.path.join(RESULTS_DIR, "bins/iphop_db_with_custom_mags"))
    input:
        bins = rules.final_mag_datasets.output.representatives,
        gtdbtk = rules.combine_denovo_gtdbtk.output.gtdbtk_dir,
        db = "/work/river/Databases/iphop_db/Jun_2025_pub_rw/"
    log: os.path.join(RESULTS_DIR, "logs/create_iphop_db.log")
    conda: os.path.join(ENV_DIR, "iphop.yaml")
    threads: config['iphop']['threads']    
    message: "Creating iphop database with custom MAGs"
    shell:
        """(date &&
        iphop add_to_db --num_threads {threads} --fna_dir {input.bins} --gtdb_dir {input.gtdbtk} --out_dir {output} --db_dir {input.db} &&
        date) &> {log}"""

# iphop on viruses
# remove / from contig names
rule fix_header_viruses:
    output:
        os.path.join(RESULTS_DIR, "viruses", "final_set_virus", "all_viruses_dereplicated_fixed.fa")
    input:
        os.path.join(RESULTS_DIR, "viruses", "final_set_virus", "all_viruses_dereplicated.fasta")
    log: os.path.join(RESULTS_DIR, "logs", "fix_header_viruses.log")
    shell:
        """(date && 
        sed 's/\//_/' {input} > {output} &&
        date) &> {log}"""

rule iphop_prediction:
    output: 
        genus = os.path.join(RESULTS_DIR, "viruses", "iphop_for_all_viruses", "Host_prediction_to_genus_m90.csv"),
        genome = os.path.join(RESULTS_DIR, "viruses", "iphop_for_all_viruses", "Host_prediction_to_genome_m90.csv")
    input: 
        viruses = os.path.join(RESULTS_DIR, "viruses", "final_set_virus", "all_viruses_dereplicated_fixed.fa"),
        db = os.path.join(RESULTS_DIR, "bins", "iphop_db_with_custom_mags")
    log: os.path.join(RESULTS_DIR, "logs", "iphop_for_all_viruses.log")
    conda: os.path.join(ENV_DIR, "iphop.yaml")
    threads: config['iphop']['threads']    
    message: "Global host prediction for viral contigs"
    shell:
        """(date && 
        iphop predict --num_threads {threads} --fa_file {input.viruses} --db_dir {input.db} --out_dir $(dirname {output.genus}) &&
        date) &> {log}"""
