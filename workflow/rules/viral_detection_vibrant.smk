# VIBRANT: output list of viruses including some proviruses whose names were changed compared to original contigs
rule db_vibrant:
    output: os.path.join(RESULTS_DIR, "logs/vibrant_db_downloaded.txt")
    conda: os.path.join(ENV_DIR, "viral_detection.yaml")
    log: os.path.join(RESULTS_DIR, "logs/vibrant_db.log")
    message: "Downloading the VIBRANT database"
    shell: """(date && sh download-db.sh && echo "Database downloaded" > {output} && date) &> {log}"""

rule vibrant:
    output: os.path.join(RESULTS_DIR, "vibrant", "{coassembly}_vibrant", "VIBRANT_final.contigs", "VIBRANT_phages_final.contigs", "final.contigs.phages_combined.fna")
    input: 
        coassembly = os.path.join(RESULTS_DIR, "megahit", "{coassembly}_megahit", "final.contigs.fa"),
        db = rules.db_vibrant.output,
    conda: os.path.join(ENV_DIR, "viral_detection.yaml")
    log: os.path.join(RESULTS_DIR, "logs", "{coassembly}_vibrant.log")
    message: "Running VIBRANT"
    shell:
        """(date && VIBRANT_run.py -i {input.coassembly} -folder $(dirname $(dirname $(dirname {output}))) && date) &> {log}"""

# First CheckV
rule db_checkv:
    output: os.path.join(RESULTS_DIR, "dbs", "checkv-db-v1.5", "genome_db", "checkv_reps.dmnd")
    log: os.path.join(RESULTS_DIR, "logs/checkv_db.log")
    message: "Downloading the CheckV database"
    shell:
        """
        (date && mkdir -p $(dirname $(dirname {output})) && cd $(dirname $(dirname $(dirname {output}))) &&
        wget https://portal.nersc.gov/CheckV/checkv-db-v1.5.tar.gz &&
        tar -zxvf checkv-db-v1.5.tar.gz && 
        cd checkv-db-v1.5/genome_db && diamond makedb --in checkv_reps.faa --db checkv_repsdate && date) &> {log}
        """

rule first_checkv:
    output: os.path.join(RESULTS_DIR, "first_checkv", "{coassembly}_first_checkv", "quality_summary.tsv")
    input: 
        vibrant = os.path.join(RESULTS_DIR, "vibrant", "{coassembly}_vibrant", "VIBRANT_final.contigs", "VIBRANT_phages_final.contigs", "final.contigs.phages_combined.fna"),
        db = rules.db_checkv.output,
    conda: os.path.join(ENV_DIR, "viral_detection.yaml")
    log: os.path.join(RESULTS_DIR, "logs", "{coassembly}_first_checkv.log")
    message: "Running the first CheckV"
    shell:
        """(date && checkv end_to_end -d $(dirname {input.db}) {input.vibrant} $(dirname {output}) && date) &> {log}"""

# Removal of complete viruses and proviruses from VIBRANT results for COBRA
rule prep_cobra:
    output:
        list = os.path.join(RESULTS_DIR, "prep_cobra", "viruses", "{coassembly}_for_COBRA.txt"),
        fna = os.path.join(RESULTS_DIR, "prep_cobra", "viruses", "{coassembly}_for_COBRA.fna"),
    input: 
        quality = os.path.join(RESULTS_DIR, "first_checkv", "{coassembly}_first_checkv", "quality_summary.tsv"),
        fna = os.path.join(RESULTS_DIR, "vibrant", "{coassembly}_vibrant", "VIBRANT_final.contigs", "VIBRANT_phages_final.contigs", "final.contigs.phages_combined.fna"),
    conda: os.path.join(ENV_DIR, "viral_detection.yaml")
    message: "Preparing COBRA input contigs"
    shell:
        """grep -v "_fragment" {input.quality} | grep -v "Complete" | tail +2 | cut -f 1 > {output.list}) && 
        seqtk subseq {input.fna} {output.list} > {output.fna}"""

# Statistics of viruses obtained with first CheckV
rule statistics_first_checkv:
    output: os.path.join(RESULTS_DIR, "first_checkv", "statistics_pre_COBRA.csv")
    input:
        vibrant_list = expand(os.path.join(RESULTS_DIR, "vibrant", "{coassembly}_vibrant", "VIBRANT_final.contigs", "VIBRANT_phages_final.contigs", "final.contigs.phages_combined.fna"), coassembly=COASSEMBLIES_NO_CONTROLS),
        checkv_list = expand(os.path.join(RESULTS_DIR, "first_checkv", "{coassembly}_first_checkv", "quality_summary.tsv"), coassembly=COASSEMBLIES_NO_CONTROLS),
        cobra_list = expand(os.path.join(RESULTS_DIR, "prep_cobra", "viruses", "{coassembly}_for_COBRA.fna"), coassembly=COASSEMBLIES_NO_CONTROLS),
    params: 
        coassemblies = COASSEMBLIES,
        results_dir = RESULTS_DIR,
    message: "Computing statistics of the first CheckV"
    shell:
        """
        echo "sample;#contigs_vibrant;#proviruses_vibrant;;#complete_contigs;#complete_proviruses;#HQ_contigs;#HQ_proviruses;#contigs_for_COBRA" > {output}
        for coassembly in {params.coassemblies}; do
            vibrant = os.path.join({params.results_dir}, "vibrant", "{coassembly}_vibrant", "VIBRANT_final.contigs", "VIBRANT_phages_final.contigs", "final.contigs.phages_combined.fna")
            checkv = os.path.join({params.results_dir}, "first_checkv", "{coassembly}_first_checkv", "quality_summary.tsv")
            cobra = os.path.join({params.results_dir}, "prep_cobra", "viruses", "{coassembly}_for_COBRA.fna")

            n_vibrant=$(grep ">" $vibrant | wc -l);
            n_vibrant_proviruses=$(grep "_fragment" $vibrant | wc -l); 
            n_complete=$(grep -P "Complete" $checkv | wc -l);
            n_complete_proviruses=$(grep -E "(_fragment|\|provirus)" $checkv | grep "Complete" | wc -l);
            n_high_quality=$(grep -P "High-quality\tHigh-quality" $checkv | wc -l);
            n_high_quality_proviruses=$(grep -E "(_fragment|\|provirus)" $checkv | grep -P "High-quality\tHigh-quality" | wc -l); 
            ncobra=$(grep ">" $cobra | wc -l); 
            echo "$sample;$n_vibrant;$n_vibrant_proviruses;$n_complete;$n_complete_proviruses;$n_high_quality;$n_high_quality_proviruses;$ncobra"
        done >> {output}
        """
