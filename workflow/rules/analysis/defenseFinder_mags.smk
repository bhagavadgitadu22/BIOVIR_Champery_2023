# WARNING: Maybe I should ordered instead for --db-type
rule defenseFinder_per_mag:
    output: os.path.join(RESULTS_DIR, "bins", "defenseFinder", "defenseFinder_{mag}", "defense_finder_systems.tsv")
    input: os.path.join(RESULTS_DIR, "bins", "bakta", "bakta_{mag}", "{mag}.ffn")
    log: os.path.join(RESULTS_DIR, "logs", "defensefinder_{mag}.log")
    conda: os.path.join(ENV_DIR, "defensefinder.yaml")
    threads: config["defensefinder"]["threads"]
    message: "Running defensefinder on each MAG separately"
    shell:
        """(date && defense-finder run -w {threads} --db-type unordered --preserve-raw --antidefense -o $(dirname {output}) {input} && date) &> {log}"""

def outputs_defenseFinder_mags(wildcards):
    checkpoint_output = checkpoints.merge_contigs_mags.get(**wildcards).output[0]
    return os.path.join(RESULTS_DIR, "bins", "defenseFinder", "defenseFinder_{i}", "defense_finder_systems.tsv",
        i=glob_wildcards(os.path.join(checkpoint_output, "{i}.fa")).i)

rule defenseFinder_all_mags:
    output: os.path.join(RESULTS_DIR, "bins", "defenseFinder", "all_MAGs_defenseFinder.csv")
    input: outputs_defenseFinder_mags
    log: os.path.join(RESULTS_DIR, "logs", "defenseFinder_mags.log")
    message: "Global defenseFinder for MAGs"
    shell:
        """(date && 
        tail -n +2 {outputs_defenseFinder} >> {output} 
        && date) &> {log}"""
