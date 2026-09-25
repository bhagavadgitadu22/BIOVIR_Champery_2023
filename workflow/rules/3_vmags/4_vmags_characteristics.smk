# geNomad for taxonomies of viruses
rule taxonomy_all_viruses:
    input: 
        viruses_taxa = expand(rules.genomad.output.taxonomy, assembly=SAMPLES_VIR),
        provirus_taxa = expand(rules.genomad.output.provirus_taxonomy, assembly=SAMPLES_VIR),
        viruses_summary = expand(rules.genomad.output.summary, assembly=SAMPLES_VIR),
    output:
        taxonomy = os.path.join(RESULTS_DIR, "viruses", "viral_characteristics", "genomad", "all_viruses_annotate", "all_viruses_taxonomy.tsv"),
        summary = os.path.join(RESULTS_DIR, "viruses", "viral_characteristics", "genomad", "all_viruses_summary", "all_viruses_virus_summary.tsv"),
    log: os.path.join(RESULTS_DIR, "logs/genomad_taxonomy_all_viruses.log")
    message: "Finding the taxonomies of the viruses with geNomad"
    shell:
        """
        (date &&
        awk 'FNR == 1 && NR != 1 {{next}} {{print}}' {input.viruses_taxa:q} {input.provirus_taxa:q} > {output.taxonomy} &&
        awk 'FNR == 1 && NR != 1 {{next}} {{print}}' {input.viruses_summary} > {output.summary} &&
        date) &> {log}
        """

# CheckV quality of all viruses
rule checkv_all_viruses:
    input: 
        db = config["checkv"]["database"],
        fna_viruses_not_derep = rules.all_combined_viruses.output,
    output:
        checkv_quality = os.path.join(RESULTS_DIR, "viruses", "viral_characteristics", "checkv", "quality_summary.tsv"),
    conda: os.path.join(ENV_DIR, "viral_detection.yaml")
    threads: config['checkv']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "final_checkv_for_all_viruses.log")
    message: "Running final CheckV"
    shell:
        """(date && checkv end_to_end -t {threads} -d {input.db} {input.fna_viruses_not_derep} $(dirname {output.checkv_quality}) && date) &> {log}"""

# get statistics about the viruses
rule statistics_viral_dataset:
    input:
        deepmicroclass = expand(rules.deepmicroclass.output, assembly=SAMPLES_VIR),
        checkv = rules.checkv_all_viruses.output.checkv_quality,
        genomad_taxonomy = rules.taxonomy_all_viruses.output.taxonomy,
        genomad_summary = rules.taxonomy_all_viruses.output.summary,
        concatemer_report=rules.combine_corrected_viral_contigs.output.concatemer_report,
        dtr_report=rules.combine_corrected_viral_contigs.output.dtr_report,
        clusters = rules.ani_for_dereplication.output.clustering_results,
    output:
        statistics = os.path.join(RESULTS_DIR, "viruses", "viral_characteristics", "statistics_viral_dataset.tsv"),
    conda: os.path.join(ENV_DIR, "viral_dereplication.yaml")
    log: os.path.join(RESULTS_DIR, "logs", "statistics_viral_dataset.log")
    message: "Combining CheckV, geNomad, circular correction, and dereplication statistics"
    shell:
        """(date && python scripts/build_viral_statistics.py \
            --deepmicroclass {input.deepmicroclass:q} \
            --checkv {input.checkv} \
            --genomad-summary {input.genomad_summary} \
            --genomad-taxonomy {input.genomad_taxonomy} \
            --concatemer-report {input.concatemer_report} \
            --dtr-report {input.dtr_report} \
            --clusters {input.clusters} \
            --output {output.statistics} && date) &> {log}"""

# One row per original assembly contig; this audit does not change the FASTA set.
rule viral_detection_report:
    input:
        predictions=expand(rules.deepmicroclass.output, assembly=SAMPLES_VIR),
        taxonomy=rules.taxonomy_all_viruses.output.taxonomy,
        summary=rules.taxonomy_all_viruses.output.summary
    output:
        report=os.path.join(RESULTS_DIR, "viruses/viral_characteristics/viral_detection_report.tsv")
    params: script=srcdir("../../scripts/build_viral_detection_report.py")
    conda: os.path.join(ENV_DIR, "viral_dereplication.yaml")
    log: os.path.join(RESULTS_DIR, "logs/viral_detection_report.log")
    shell:
        """python {params.script:q} --deepmicroclass {input.predictions:q} --taxonomy {input.taxonomy:q} \
            --summary {input.summary:q} --output {output.report:q} > {log:q} 2>&1"""
