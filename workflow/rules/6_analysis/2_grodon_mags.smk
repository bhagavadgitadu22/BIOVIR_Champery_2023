# Preparation of gRodon environment
rule create_r_envt_grodon:
    output: os.path.join(RESULTS_DIR, "grodon_envt.txt")
    conda: os.path.join(ENV_DIR, "grodon.yaml")
    log: os.path.join(RESULTS_DIR, "logs", "grodon_envt.log")
    shell:
        """(date && 
        Rscript scripts/r_envt_grodon.R && 
        touch {output} && 
        date) &> {log}"""

# Estimation of growth rate of each MAG
rule grodon_per_mag:
    output: os.path.join(RESULTS_DIR, "bins", "grodon", "{mag}_grodon_temp10.csv")
    input: 
        envt = rules.create_r_envt_grodon.output,
        cds = os.path.join(RESULTS_DIR, "bins", "bakta", "bakta_{mag}", "{mag}.ffn")
    log: os.path.join(RESULTS_DIR, "logs", "grodon_{mag}.log")
    conda: os.path.join(ENV_DIR, "grodon.yaml")
    message: "Running gRodon on each MAG separately"
    shell:
        """(date && Rscript scripts/grodon_script_per_MAG.R {wildcards.mag} {input.cds} {output} && date) &> {log}"""

def outputs_grodon(wildcards):
    checkpoint_output = checkpoints.merge_contigs_mags.get(**wildcards).output[0]
    wildcard_matches = glob_wildcards(os.path.join(checkpoint_output, "{i}.fa"))
    output_paths = [os.path.join(RESULTS_DIR, "bins", "grodon", f"{i}_grodon_temp10.csv") for i in wildcard_matches.i]
    return output_paths

rule global_grodon:
    output: os.path.join(RESULTS_DIR, "bins", "grodon", "all_grodon_temp10.csv")
    input: outputs_grodon
    log: os.path.join(RESULTS_DIR, "logs", "grodon_all.log")
    message: "Global gRodon"
    shell:
        """(date && 
        echo '"MAG","CUBHE","GC","GCdiv","ConsistencyHE","CUB","CPB","FilteredSequences","nHE","dCUB","OGT","d","LowerCI","UpperCI"' > {output}
        for f in {input}; do
            tail -n +2 $f
        done >> {output} &&
        date) &> {log}"""

rule growth_per_sample:
    output: 
        data = os.path.join(RESULTS_DIR, "plots", "grodon", "doubling_time_per_sample.csv"),
        plot_rock = os.path.join(RESULTS_DIR, "plots", "grodon", "doubling_time_per_rock.pdf"),
        plot_coupon = os.path.join(RESULTS_DIR, "plots", "grodon", "doubling_time_per_coupon.pdf")
    input: 
        coverages = rules.only_final_coverage_mags.output,
        grodon = rules.global_grodon.output
    log: os.path.join(RESULTS_DIR, "logs", "grodon_all.log")
    conda: os.path.join(ENV_DIR, "R.yaml")
    message: "Plots for gRodon"
    shell:
        """(date && 
        Rscript scripts/doubling_time_per_sample.R {input.coverages} {input.grodon} {output.data} {output.plot_rock} {output.plot_coupon} &&
        date) &> {log}"""
