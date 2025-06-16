rule filter_length_2000_all:
    input: expand(os.path.join(RESULTS_DIR, "megahit", "{assembly}_megahit", "{assembly}.filtered2000.renamed.contigs.fa"), assembly=SAMPLES)

rule filter_length_2000:
    output: os.path.join(RESULTS_DIR, "megahit", "{assembly}_megahit", "{assembly}.filtered2000.renamed.contigs.fa")
    input: os.path.join(RESULTS_DIR, "megahit", "{assembly}_megahit", "{assembly}.renamed.contigs.fa")
    conda: os.path.join(ENV_DIR, "viral_detection.yaml")
    threads: config["filter_length"]["threads"]
    log: os.path.join(RESULTS_DIR, "logs/mapping/assembly_subsampled_{assembly}.log")
    message: "Remove contigs less than 2.0kb"
    shell:
        """(date && seqkit seq -j {threads} --remove-gaps -o {output} -m 2000 {input} && date) &> {log}"""

# VIBRANT: output list of viruses including some proviruses whose names were changed compared to original contigs
rule db_vibrant:
    output: os.path.join(RESULTS_DIR, "logs/vibrant_db_downloaded.txt")
    conda: os.path.join(ENV_DIR, "viral_detection.yaml")
    threads: config['vibrant']['threads']
    log: os.path.join(RESULTS_DIR, "logs/vibrant_db.log")
    message: "Downloading the VIBRANT database"
    shell: """(date && download-db.sh && echo "Database downloaded" > {output} && date) &> {log}"""

rule vibrant:
    output: os.path.join(RESULTS_DIR, "viruses", "vibrant", "VIBRANT_{sample}_{type}.filtered2000.renamed.contigs", "VIBRANT_phages_{sample}_{type}.filtered2000.renamed.contigs", "{sample}_{type}.filtered2000.renamed.contigs.phages_combined.fna")
    input: 
        assembly = os.path.join(RESULTS_DIR, "megahit", "{sample}_{type}_megahit", "{sample}_{type}.filtered2000.renamed.contigs.fa"),
        #db = rules.db_vibrant.output,
        db = "/work/river/Databases/Vibrant/databases",
        db2 = "/work/river/Databases/Vibrant/files"
    params:
        virome = lambda wildcards: "-virome" if wildcards.type == "VG" else ""
    conda: os.path.join(ENV_DIR, "viral_detection.yaml")
    threads: config['vibrant']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "{sample}_{type}_vibrant.log")
    message: "Running VIBRANT"
    shell:
        """(date && VIBRANT_run.py -t {threads} -i {input.assembly} -d {input.db} -m {input.db2} -folder $(dirname $(dirname $(dirname {output}))) {params.virome} && date) &> {log}"""

# geNomad for extra viruses
rule db_genomad:
    output: os.path.join(RESULTS_DIR, "dbs", "genomad_db", "genomad_marker_metadata.tsv")
    log: os.path.join(RESULTS_DIR, "logs/genomad_db.log")
    conda: os.path.join(ENV_DIR, "viral_taxonomy.yaml")
    message: "Downloading the geNomad database"
    shell:
        """
        (date && cd $(dirname $(dirname {output})) &&
        wget -nc https://zenodo.org/records/14886553/files/genomad_db_v1.9.tar.gz && 
        tar --skip-old-files -zxvf genomad_db_v1.9.tar.gz && date) &> {log}
        """

rule genomad:
    output: os.path.join(RESULTS_DIR, "viruses", "genomad", "geNomad_{sample}_{type}.filtered2000.renamed.contigs", "{sample}_{type}.filtered2000.renamed.contigs_summary", "{sample}_{type}.filtered2000.renamed.contigs_virus.fna")
    input: 
        assembly = os.path.join(RESULTS_DIR, "megahit", "{sample}_{type}_megahit", "{sample}_{type}.filtered2000.renamed.contigs.fa"),
        db = os.path.join(RESULTS_DIR, "dbs", "genomad_db", "genomad_marker_metadata.tsv"),
    params:
        virome = lambda wildcards: "metagenome" if wildcards.type == "VG" else "virome"
    conda: os.path.join(ENV_DIR, "viral_taxonomy.yaml")
    threads: config['genomad']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "{sample}_{type}_genomad.log")
    message: "Finding extra viruses with geNomad"
    shell:
        "(date && genomad end-to-end --threads {threads} --enable-score-calibration --composition {params.virome} --max-fdr 0.05 {input.assembly} $(dirname $(dirname {output})) $(dirname {input.db}) && date) &> {log}"

# First CheckV
rule db_checkv:
    output: os.path.join(RESULTS_DIR, "dbs", "checkv-db-v1.5", "genome_db", "checkv_reps.dmnd")
    log: os.path.join(RESULTS_DIR, "logs/checkv_db.log")
    conda: os.path.join(ENV_DIR, "viral_detection.yaml")
    message: "Downloading the CheckV database"
    shell:
        """
        (date && mkdir -p $(dirname $(dirname {output})) && cd $(dirname $(dirname $(dirname {output}))) &&
        wget -nc https://portal.nersc.gov/CheckV/checkv-db-v1.5.tar.gz &&
        tar --skip-old-files -zxvf checkv-db-v1.5.tar.gz && 
        cd checkv-db-v1.5/genome_db && diamond makedb --in checkv_reps.faa --db checkv_reps && date) &> {log}
        """

rule combine_vibrant_and_genomad:
    output: 
        combined_viruses_not_derep = temp(os.path.join(RESULTS_DIR, "viruses", "combined_viruses_for_first_checkv", "combined_viruses_{assembly}_not_derep.fna")),
        combined_viruses = os.path.join(RESULTS_DIR, "viruses", "combined_viruses_for_first_checkv", "combined_viruses_{assembly}.fna"),
    input:
        vibrant = os.path.join(RESULTS_DIR, "viruses", "vibrant", "VIBRANT_{assembly}.filtered2000.renamed.contigs", "VIBRANT_phages_{assembly}.filtered2000.renamed.contigs", "{assembly}.filtered2000.renamed.contigs.phages_combined.fna"),
        genomad = os.path.join(RESULTS_DIR, "viruses", "genomad", "geNomad_{assembly}.filtered2000.renamed.contigs", "{assembly}.filtered2000.renamed.contigs_summary", "{assembly}.filtered2000.renamed.contigs_virus.fna"),
    conda: os.path.join(ENV_DIR, "viral_detection.yaml")
    log: os.path.join(RESULTS_DIR, "logs", "{assembly}_combined_viruses_for_first_checkv.log")
    message: "Combining viruses for first CheckV"
    shell:
        """(date && cat {input.vibrant} {input.genomad} > {output.combined_viruses_not_derep} && 
        seqkit rmdup -n {output.combined_viruses_not_derep} > {output.combined_viruses} && date) &> {log}"""        

rule first_checkv:
    output: 
        checkv_quality = os.path.join(RESULTS_DIR, "viruses", "first_checkv", "{assembly}_first_checkv", "quality_summary.tsv"),
        checkv_proviruses = os.path.join(RESULTS_DIR, "viruses", "first_checkv", "{assembly}_first_checkv", "proviruses.fna"),
    input: 
        #db = rules.db_checkv.output,
        combined_viruses = os.path.join(RESULTS_DIR, "viruses", "combined_viruses_for_first_checkv", "combined_viruses_{assembly}.fna")
    conda: os.path.join(ENV_DIR, "viral_detection.yaml")
    threads: config['checkv']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "{assembly}_first_checkv.log")
    message: "Running the first CheckV per assembly"
    shell:
        """(date && checkv end_to_end -t {threads} -d /work/river/Databases/checkv-db-v1.5 {input.combined_viruses} $(dirname {output.checkv_quality}) && date) &> {log}"""

# Statistics of viruses obtained with first CheckV
rule run_until_first_checkv:
    output: os.path.join(RESULTS_DIR, "logs", "run_until_first_checkv.done")
    input:
        vibrant_list = expand(os.path.join(RESULTS_DIR, "viruses", "vibrant", "VIBRANT_{assembly}.filtered2000.renamed.contigs", "VIBRANT_phages_{assembly}.filtered2000.renamed.contigs", "{assembly}.filtered2000.renamed.contigs.phages_combined.fna"), assembly=SAMPLES_VIR),
        genomad_list = expand(os.path.join(RESULTS_DIR, "viruses", "genomad", "geNomad_{assembly}.filtered2000.renamed.contigs", "{assembly}.filtered2000.renamed.contigs_summary", "{assembly}.filtered2000.renamed.contigs_virus.fna"), assembly=SAMPLES_VIR),
        combined_list = expand(os.path.join(RESULTS_DIR, "viruses", "combined_viruses_for_first_checkv", "combined_viruses_{assembly}.fna"), assembly=SAMPLES_VIR),
        checkv_list = expand(os.path.join(RESULTS_DIR, "viruses", "first_checkv", "{assembly}_first_checkv", "quality_summary.tsv"), assembly=SAMPLES_VIR),
    shell:
        """touch {output}"""
