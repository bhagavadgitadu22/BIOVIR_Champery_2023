rule defenseFinder_update:
    output: os.path.join(RESULTS_DIR, "logs", "defensefinder_update.txt")
    log: os.path.join(RESULTS_DIR, "logs", "defensefinder_update.log")
    conda: os.path.join(ENV_DIR, "defensefinder.yaml")
    shell:
        """(date && defense-finder update && date) > {output}"""

# WARNING: Maybe I should ordered instead for --db-type
rule defenseFinder_per_mag:
    output: os.path.join(RESULTS_DIR, "bins", "defenseFinder", "defenseFinder_{mag}", "{mag}_defense_finder_systems.tsv")
    input: 
        bakta = os.path.join(RESULTS_DIR, "bins", "bakta", "bakta_{mag}", "{mag}.faa"),
        update = rules.defenseFinder_update.output
    log: os.path.join(RESULTS_DIR, "logs", "defensefinder_{mag}.log")
    conda: os.path.join(ENV_DIR, "defensefinder.yaml")
    threads: config['defensefinder']['threads']
    message: "Running defenseFinder on each MAG separately"
    shell:
        """(date && defense-finder run -w {threads} --preserve-raw --antidefensefinder -o $(dirname {output}) {input.bakta} && date) &> {log}"""

def outputs_defenseFinder_mags(wildcards):
    checkpoint_output = checkpoints.merge_contigs_mags.get(**wildcards).output[0]
    wildcard_matches = glob_wildcards(os.path.join(checkpoint_output, "{i}.fa"))
    output_paths = [os.path.join(RESULTS_DIR, "bins", "defenseFinder", f"defenseFinder_{i}", f"{i}_defense_finder_systems.tsv") for i in wildcard_matches.i]
    return output_paths

rule defenseFinder_all_mags:
    output: os.path.join(RESULTS_DIR, "bins", "defenseFinder", "all_MAGs_defenseFinder.tsv")
    input: outputs_defenseFinder_mags
    log: os.path.join(RESULTS_DIR, "logs", "defenseFinder_mags.log")
    message: "Global defenseFinder for MAGs"
    shell:
        """(date && 
        echo "sys_id    type  subtype   activity  sys_beg   sys_end   protein_in_syst   genes_count   name_of_profiles_in_sys" > {output}
        for f in {input}; do 
            tail -n +2 $f
        done >> {output} && 
        date) &> {log}"""
