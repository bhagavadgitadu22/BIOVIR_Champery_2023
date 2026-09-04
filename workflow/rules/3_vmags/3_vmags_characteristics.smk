# circularity correction for viruses
rule fix_circular_viral_contigs:
    output:
        corrected = os.path.join(RESULTS_DIR, "viruses", "final_set_virus", "all_viruses_circularity_fixed", "viruses_with_circularity_fixed.fasta"),
        concatemer_report = os.path.join(RESULTS_DIR, "viruses", "final_set_virus", "all_viruses_circularity_fixed", "breaking_concatemers_report.csv"),
        dtr_report = os.path.join(RESULTS_DIR, "viruses", "final_set_virus", "all_viruses_circularity_fixed", "breaking_dtr_report.csv")
    input: rules.all_combined_viruses.output
    conda: os.path.join(ENV_DIR, "dereplication.yaml")
    threads: config['blast']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "fix_circular_viral_contigs.log")
    shell:
        """
        (date &&
        python scripts/correct_phage_contigs.py --threads {threads} --fasta {input} --out_fasta {output.corrected} --out_concatemer_report {output.concatemer_report} --out_dtr_report {output.dtr_report} &&
        date) &> {log}
        """

# geNomad for taxonomies of viruses
rule taxonomy_all_viruses:
    output:
        taxonomy = os.path.join(RESULTS_DIR, "viruses", "final_set_virus", "all_viruses_genomad", "all_viruses_annotate", "all_viruses_taxonomy.tsv"),
        summary = os.path.join(RESULTS_DIR, "viruses", "final_set_virus", "all_viruses_genomad", "all_viruses_summary", "all_viruses_virus_summary.tsv"),
    input: 
        viruses_taxa = expand(rules.genomad.output.taxonomy, assembly=SAMPLES_VIR),
        viruses_summary = expand(rules.genomad.output.summary, assembly=SAMPLES_VIR),
    log:
        os.path.join(RESULTS_DIR, "logs/genomad_taxonomy_all_viruses.log")
    message: "Finding the taxonomies of the viruses with geNomad"
    shell:
        """
        (date &&
        awk 'FNR == 1 && NR != 1 {{next}} {{print}}' {input.viruses_taxa} > {output.taxonomy} &&
        awk 'FNR == 1 && NR != 1 {{next}} {{print}}' {input.viruses_summary} > {output.summary} &&
        date) &> {log}
        """

# CheckV quality of all viruses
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

rule checkv_all_viruses:
    output:
        checkv_quality = os.path.join(RESULTS_DIR, "viruses", "final_set_virus", "all_viruses_checkv", "quality_summary.tsv"),
    input: 
        #db = rules.db_checkv.output,
        fna_viruses_not_derep = rules.all_combined_viruses.output,
    conda: os.path.join(ENV_DIR, "viral_detection.yaml")
    threads: config['checkv']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "final_checkv_for_all_viruses.log")
    message: "Running final CheckV"
    shell:
        """(date && checkv end_to_end -t {threads} -d /work/river/Databases/checkv-db-v1.5 {input.fna_viruses_not_derep} $(dirname {output.checkv_quality}) && date) &> {log}"""

# get statistics about the viruses
rule statistics_viral_dataset:
    output:
        statistics = os.path.join(RESULTS_DIR, "viruses", "final_set_virus", "statistics_viral_dataset.tsv"),
    input:
        checkv = rules.checkv_all_viruses.output.checkv_quality,
        genomad_taxonomy = rules.taxonomy_all_viruses.output.taxonomy,
        genomad_summary = rules.taxonomy_all_viruses.output.summary,
        concatemer_report = rules.fix_circular_viral_contigs.output.concatemer_report,
        dtr_report = rules.fix_circular_viral_contigs.output.dtr_report,
        clusters = rules.ani_for_dereplication.output.clustering_results,
    conda: os.path.join(ENV_DIR, "dereplication.yaml")
    log: os.path.join(RESULTS_DIR, "logs", "statistics_viral_dataset.log")
    message: "Combining CheckV, geNomad, circular correction, and dereplication statistics"
    shell:
        """(date && python scripts/build_viral_statistics.py \
            --checkv {input.checkv} \
            --genomad-summary {input.genomad_summary} \
            --genomad-taxonomy {input.genomad_taxonomy} \
            --concatemer-report {input.concatemer_report} \
            --dtr-report {input.dtr_report} \
            --clusters {input.clusters} \
            --output {output.statistics} && date) &> {log}"""
