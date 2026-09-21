# classifying contigs with DeepMicroClass to separate viral from non-viral contigs
rule deepmicroclass:
    input: rules.filter_length_1000.output
    output: os.path.join(RESULTS_DIR, "deepmicroclass", "{assembly}_deepmicroclass", "{assembly}_pred_one-hot_hybrid.tsv")
    conda: os.path.join(ENV_DIR, "deepmicroclass.yaml")
    threads: config["deepmicroclass"]["threads"]
    log: os.path.join(RESULTS_DIR, "logs", "deepmicroclass_{assembly}.log")
    message: "Classifying contigs with DeepMicroClass to separate viral from non-viral contigs"
    shell:
        """
        (date &&
        prediction_dir=$(mktemp -d) &&
        trap 'rm -rf "$prediction_dir"' EXIT &&
        DeepMicroClass predict -i {input:q} -o "$prediction_dir" &&
        predictions=("$prediction_dir"/*_pred_one-hot_hybrid.tsv) &&
        test "${{#predictions[@]}}" -eq 1 &&
        mv "${{predictions[0]}}" {output:q} &&
        date) &> {log}
        """

rule abundance_per_class:
    input: 
        bam=os.path.join(RESULTS_DIR, "bins", "minimap2", "pairs_merged", "{assembly}_vs_{assembly}_sorted_mapping.bam"),
        pred=os.path.join(RESULTS_DIR, "deepmicroclass", "{assembly}_deepmicroclass", "{assembly}_pred_one-hot_hybrid.tsv")
    output: os.path.join(RESULTS_DIR, "deepmicroclass", "{assembly}_deepmicroclass", "{assembly}_abundance_per_class.tsv")
    conda: os.path.join(ENV_DIR, "coverage.yaml")
    log: os.path.join(RESULTS_DIR, "logs", "abundance_per_class_{assembly}.log")
    message: "Calculating abundance per class with DeepMicroClass"
    shell:
        """
        (date && 
        python scripts/abundance_per_class.py --bam {input.bam:q} \
            --predictions {input.pred:q} --sample {wildcards.assembly:q} --output {output:q} &&
        date) &> {log}
        """

rule deepmicroclass_all:
    input: 
        predictions = expand(os.path.join(RESULTS_DIR, "deepmicroclass", "{assembly}_deepmicroclass", "{assembly}_pred_one-hot_hybrid.tsv"), assembly=SAMPLES),
        class_abundances = expand(os.path.join(RESULTS_DIR, "deepmicroclass", "{assembly}_deepmicroclass", "{assembly}_abundance_per_class.tsv"), assembly=SAMPLES)
    output: 
        combined = os.path.join(RESULTS_DIR, "deepmicroclass", "all_deepmicroclass_predictions.tsv"),
        stats = os.path.join(RESULTS_DIR, "deepmicroclass", "all_deepmicroclass_stats.tsv")
    message: "Combining DeepMicroClass relative abundances for all samples"
    shell:
        """
        awk 'FNR == 1 && NR != 1 {{next}} {{print}}' {input.predictions} > {output.combined} &&
        awk 'FNR == 1 && NR != 1 {{next}} {{print}}' {input.class_abundances} > {output.stats}
        """
