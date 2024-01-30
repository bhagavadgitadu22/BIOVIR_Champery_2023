# VIBRANT: output list of viruses including some proviruses whose names were changed compared to original contigs
rule vibrant:
    output: os.path.join(RESULTS_DIR, "vibrant", "VIBRANT_{coassembly}", "VIBRANT_phages_{coassembly}", "{coassembly}.phages_combined.fna")
    input: os.path.join(RESULTS_DIR, "megahit", "{coassembly}_megahit", "final.contigs.fa")
    conda: os.path.join(ENV_DIR, "viral_detection.yaml")
    params: os.path.join(RESULTS_DIR, "vibrant")
    log: os.path.join(RESULTS_DIR, "logs", "{coassembly}_vibrant.log")
    message: "Running VIBRANT"
    shell:
        """VIBRANT_run.py -i {input} -folder {params}) -l 1000 -no_plot &> {log}"""

# First CheckV
rule db_checkv:
    output: os.path.join(RESULTS_DIR, "dbs/checkv-db-v1.5/README.txt")
    log: os.path.join(RESULTS_DIR, "logs/checkv_db.log")
    message: "Downloading the CheckV database"
    shell:
        """
        (date && mkdir -P $(dirname {output}) &&
        wget -P $(dirname $(dirname {output})) https://portal.nersc.gov/CheckV/checkv-db-v1.5.tar.gz &&
        cd $(dirname $(dirname {output})) && tar -zxvf checkv-db-v1.5.tar.gz && date) &> {log}
        """

rule first_checkv:
    output: os.path.join(RESULTS_DIR, "first_checkv", "{coassembly}_first_checkv", "quality_summary.tsv")
    input: os.path.join(RESULTS_DIR, "vibrant", "VIBRANT_{coassembly}", "VIBRANT_phages_{coassembly}", "{coassembly}.phages_combined.fna")
    params: rules.db_checkv.output
    conda: os.path.join(ENV_DIR, "viral_detection.yaml")
    log: os.path.join(RESULTS_DIR, "logs", "{coassembly}_first_checkv.log")
    message: "Running the first CheckV"
    shell:
        """(date && checkv end_to_end -d $(dirname {params.DB}) {input} $(dirname {output}) && date) &> {log}"""

# Removal of complete viruses and proviruses from VIBRANT results for COBRA
rule prep_cobra:
    output:
        list = os.path.join(RESULTS_DIR, "prep_cobra", "viruses", "{coassembly}_for_COBRA.txt"),
        fna = os.path.join(RESULTS_DIR, "prep_cobra", "viruses", "{coassembly}_for_COBRA.fna"),
    input: 
        quality = os.path.join(RESULTS_DIR, "first_checkv", "{coassembly}_first_checkv", "quality_summary.tsv"),
        fna = os.path.join(RESULTS_DIR, "vibrant", "VIBRANT_{coassembly}", "VIBRANT_phages_{coassembly}", "{coassembly}.phages_combined.fna"),
    conda: os.path.join(ENV_DIR, "viral_detection.yaml")
    log: os.path.join(RESULTS_DIR, "logs", "{coassembly}_prep_cobra.log")
    shell:
        """(date &&
        grep -v "_fragment" {input.quality} | grep -v "Complete" | tail +2 | cut -f 1 > {output.list}) && 
        seqtk subseq {input.fna} {output.list} > {output.fna} && date) &> {log}"""

# Statistics of viruses obtained with first CheckV
rule statistics_first_checkv:
    output: os.path.join(RESULTS_DIR, "first_checkv", "statistics_pre_COBRA.csv")
    input: expand({ \
            "vibrant": os.path.join(RESULTS_DIR, "vibrant", "VIBRANT_{coassembly}", "VIBRANT_phages_{coassembly}", "{coassembly}.phages_combined.fna") \
            "checkv": os.path.join(RESULTS_DIR, "first_checkv", "{coassembly}_first_checkv", "quality_summary.tsv"), \
            "cobra": os.path.join(RESULTS_DIR, "prep_cobra", "viruses", "{coassembly}_for_COBRA.fna")}, coassembly=COASSEMBLIES)
    shell:
        """
        echo "sample;#contigs_vibrant;#proviruses_vibrant;;#complete_contigs;#complete_proviruses;#HQ_contigs;#HQ_proviruses;#contigs_for_COBRA" > {output}
        for coass in {input}; do
            n_vibrant=$(grep ">" $coass["vibrant"] | wc -l);
            n_vibrant_proviruses=$(grep "_fragment" $coass["vibrant"] | wc -l); 
            n_complete=$(grep -P "Complete" $coass["checkv"] | wc -l);
            n_complete_proviruses=$(grep -E "(_fragment|\|provirus)" $coass["checkv"] | grep "Complete" | wc -l);
            n_high_quality=$(grep -P "High-quality\tHigh-quality" $coass["checkv"] | wc -l);
            n_high_quality_proviruses=$(grep -E "(_fragment|\|provirus)" $coass["checkv"] | grep -P "High-quality\tHigh-quality" | wc -l); 
            ncobra=$(grep ">" contigs_for_cobra/fna_contigs/contigs_cobra_${sample}.fna | wc -l); 
            echo "$sample;$n_vibrant;$n_vibrant_proviruses;$n_complete;$n_complete_proviruses;$n_high_quality;$n_high_quality_proviruses;$ncobra"
        done >> {output}
        """

