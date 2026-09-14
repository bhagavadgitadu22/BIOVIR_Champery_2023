# Correcting viral contigs to remove likely concatemers and terminal repeats
rule fix_circular_viral_contigs_per_sample:
    input:
        rules.genomad.output.fasta
    output:
        corrected=os.path.join(RESULTS_DIR, "viruses", "genomad_circularised", "{assembly}", "circular_viruses.fasta"),
        concatemer_report=os.path.join(RESULTS_DIR, "viruses", "genomad_circularised", "{assembly}", "breaking_concatemers_report.csv"),
        dtr_report=os.path.join(RESULTS_DIR, "viruses", "genomad_circularised", "{assembly}", "breaking_dtr_report.csv")
    params:
        min_identity=95,
        min_repeat=90,
        min_coverage=90,
        max_distance=20
    conda: os.path.join(ENV_DIR, "viral_dereplication.yaml")
    threads: config['blast']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "fix_circular_viral_contigs", "{assembly}.log")
    message: "Correcting likely viral concatemers and terminal repeats in {wildcards.assembly}"
    shell:
        """
        (date &&
        python scripts/correct_phage_contigs.py --threads {threads} --fasta {input} \
            --min_identity {params.min_identity} --min_repeat {params.min_repeat} --min_coverage {params.min_coverage} --max_distance {params.max_distance} \
            --out_fasta {output.corrected} --out_concatemer_report {output.concatemer_report} --out_dtr_report {output.dtr_report} &&
        date) &> {log}
        """

# Validate and atomically publish the pooled outputs expected downstream.
rule combine_corrected_viral_contigs:
    input:
        corrected=expand(os.path.join(RESULTS_DIR, "viruses", "genomad_circularised", "{assembly}", "circular_viruses.fasta"), assembly=SAMPLES_VIR),
        concatemer_reports=expand(os.path.join(RESULTS_DIR, "viruses", "genomad_circularised", "{assembly}", "breaking_concatemers_report.csv"), assembly=SAMPLES_VIR),
        dtr_reports=expand(os.path.join(RESULTS_DIR, "viruses", "genomad_circularised", "{assembly}", "breaking_dtr_report.csv"), assembly=SAMPLES_VIR)
    output:
        corrected=os.path.join(RESULTS_DIR, "viruses", "final_set_virus", "all_viruses_circularity_fixed", "circular_viruses.fasta"),
        concatemer_report=os.path.join(RESULTS_DIR, "viruses", "final_set_virus", "all_viruses_circularity_fixed", "breaking_concatemers_report.csv"),
        dtr_report=os.path.join(RESULTS_DIR, "viruses", "final_set_virus", "all_viruses_circularity_fixed", "breaking_dtr_report.csv")
    conda:
        os.path.join(ENV_DIR, "viral_dereplication.yaml")
    message:
        "Validating and combining sample-specific viral correction results"
    script:
        "../../scripts/combine_corrected_viral_contigs.py"

rule extract_dereplicated_circular_viral_contigs:
    input: 
        list_viruses_derep=os.path.join(RESULTS_DIR, "viruses", "final_set_virus", "all_viruses_dereplicated.txt"),
        circular_viruses=rules.combine_corrected_viral_contigs.output.corrected
    output:
        circular_viruses = os.path.join(RESULTS_DIR, "viruses", "final_set_virus", "all_viruses_circularity_fixed", "circular_viruses_dereplicated.fasta")
    conda: os.path.join(ENV_DIR, "uscg.yaml")
    log: os.path.join(RESULTS_DIR, "logs", "extract_circular_viral_contigs.log")
    message: "Extracting circular viral contigs"
    shell:
        """
        (date && seqtk subseq {input.circular_viruses} {input.list_viruses_derep} > {output.circular_viruses} && date) &> {log}
        """
