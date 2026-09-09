# using not dereplication viruses here to get final statistics on all viruses
# circularity correction for viruses
rule fix_circular_viral_contigs:
    output:
        corrected = os.path.join(RESULTS_DIR, "viruses", "final_set_virus", "all_viruses_circularity_fixed", "circular_viruses.fasta"),
        concatemer_report = os.path.join(RESULTS_DIR, "viruses", "final_set_virus", "all_viruses_circularity_fixed", "breaking_concatemers_report.csv"),
        dtr_report = os.path.join(RESULTS_DIR, "viruses", "final_set_virus", "all_viruses_circularity_fixed", "breaking_dtr_report.csv")
    input: rules.all_combined_viruses.output
    conda: os.path.join(ENV_DIR, "viral_dereplication.yaml")
    threads: config['blast']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "fix_circular_viral_contigs.log")
    shell:
        """
        (date &&
        python scripts/correct_phage_contigs.py --threads {threads} --fasta {input} --out_fasta {output.corrected} --out_concatemer_report {output.concatemer_report} --out_dtr_report {output.dtr_report} &&
        date) &> {log}
        """

rule extract_dereplicated_circular_viral_contigs:
    output:
        circular_viruses = os.path.join(RESULTS_DIR, "viruses", "final_set_virus", "all_viruses_circularity_fixed", "circular_viruses_dereplicated.fasta")
    input: 
        list_viruses_derep = rules.viruses_dereplicated.output.list_viruses_derep,
        circular_viruses =rules.fix_circular_viral_contigs.output.corrected
    conda: os.path.join(ENV_DIR, "uscg.yaml")
    log: os.path.join(RESULTS_DIR, "logs", "extract_circular_viral_contigs.log")
    message: "Extracting circular viral contigs"
    shell:
        """
        (date && seqtk subseq {input.circular_viruses} {input.list_viruses_derep} > {output.circular_viruses} && date) &> {log}
        """

# geNomad for taxonomies of viruses
rule taxonomy_all_viruses:
    output:
        taxonomy = os.path.join(RESULTS_DIR, "viruses", "viral_characteristics", "genomad", "all_viruses_annotate", "all_viruses_taxonomy.tsv"),
        summary = os.path.join(RESULTS_DIR, "viruses", "viral_characteristics", "genomad", "all_viruses_summary", "all_viruses_virus_summary.tsv"),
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
rule checkv_all_viruses:
    output:
        checkv_quality = os.path.join(RESULTS_DIR, "viruses", "viral_characteristics", "checkv", "quality_summary.tsv"),
    input: 
        db = config["checkv"]["database"],
        fna_viruses_not_derep = rules.all_combined_viruses.output,
    conda: os.path.join(ENV_DIR, "viral_detection.yaml")
    threads: config['checkv']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "final_checkv_for_all_viruses.log")
    message: "Running final CheckV"
    shell:
        """(date && checkv end_to_end -t {threads} -d {input.db} {input.fna_viruses_not_derep} $(dirname {output.checkv_quality}) && date) &> {log}"""

# get statistics about the viruses
rule statistics_viral_dataset:
    output:
        statistics = os.path.join(RESULTS_DIR, "viruses", "viral_characteristics", "statistics_viral_dataset.tsv"),
    input:
        checkv = rules.checkv_all_viruses.output.checkv_quality,
        genomad_taxonomy = rules.taxonomy_all_viruses.output.taxonomy,
        genomad_summary = rules.taxonomy_all_viruses.output.summary,
        concatemer_report = rules.fix_circular_viral_contigs.output.concatemer_report,
        dtr_report = rules.fix_circular_viral_contigs.output.dtr_report,
        clusters = rules.ani_for_dereplication.output.clustering_results,
    conda: os.path.join(ENV_DIR, "viral_dereplication.yaml")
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
