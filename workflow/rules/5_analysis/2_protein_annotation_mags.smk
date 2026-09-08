# bakta annotation of each MAG
rule bakta_per_mag:
    output: 
        ffn = os.path.join(RESULTS_DIR, "bins", "final_set_bins", "bakta", "bakta_{mag}", "{mag}.ffn"),
        faa = os.path.join(RESULTS_DIR, "bins", "final_set_bins", "bakta", "bakta_{mag}", "{mag}.faa")
    input: 
        mag = os.path.join(RESULTS_DIR, "bins", "final_set_bins", "finalMergedBins", "{mag}.fa"),
        db = "/work/river/Databases/Bakta_v6/db"
    log: os.path.join(RESULTS_DIR, "logs", "bakta_{mag}.log")
    conda: os.path.join(ENV_DIR, "bakta.yaml")
    threads: config['bakta']['threads']
    message: "Running bakta on each MAG separately"
    shell:
        """(date && 
        bakta --threads {threads} --db {input.db} --verbose --force --output $(dirname {output.faa}) --prefix {wildcards.mag} --meta {input.mag} && 
        date) &> {log}"""

def outputs_bakta_mags(wildcards):
    checkpoint_output = checkpoints.merge_contigs_mags.get(**wildcards).output[0]
    wildcard_matches = glob_wildcards(os.path.join(checkpoint_output, "{i}.fa"))
    output_paths = [os.path.join(RESULTS_DIR, "bins", "final_set_bins", "bakta", f"bakta_{i}", f"{i}.faa") for i in wildcard_matches.i]
    return output_paths

rule annotate_all_mags:
    input: outputs_bakta_mags

# defenseFinder on each MAG
rule defenseFinder_update:
    output: os.path.join(RESULTS_DIR, "logs", "defensefinder_update.txt")
    log: os.path.join(RESULTS_DIR, "logs", "defenseFinder_update.log")
    conda: os.path.join(ENV_DIR, "defensefinder.yaml")
    message: "Updating defenseFinder database"
    shell:
        """(date && defense-finder update && date) &> {log}"""

rule defenseFinder_per_mag:
    output: os.path.join(RESULTS_DIR, "bins", "final_set_bins", "defenseFinder", "defenseFinder_{mag}", "{mag}_defense_finder_systems.tsv")
    input: 
        bakta = os.path.join(RESULTS_DIR, "bins", "final_set_bins", "bakta", "bakta_{mag}", "{mag}.faa"),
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
    output_paths = [os.path.join(RESULTS_DIR, "bins", "final_set_bins", "defenseFinder", f"defenseFinder_{i}", f"{i}_defense_finder_systems.tsv") for i in wildcard_matches.i]
    return output_paths

rule defenseFinder_all_mags:
    output: os.path.join(RESULTS_DIR, "bins", "final_set_bins", "defenseFinder", "all_MAGs_defenseFinder.tsv")
    input: outputs_defenseFinder_mags
    log: os.path.join(RESULTS_DIR, "logs", "defenseFinder_mags.log")
    message: "Global defenseFinder for MAGs"
    shell:
        """(date && 
        echo -e 'sys_id\ttype\tsubtype\tactivity\tsys_beg\tsys_end\tprotein_in_syst\tgenes_count\tname_of_profiles_in_sys' > {output}
        for f in {input}; do 
            tail -n +2 $f
        done >> {output} && 
        date) &> {log}"""
