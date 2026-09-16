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
    input: 
        envt = rules.create_r_envt_grodon.output,
        ffn = os.path.join(RESULTS_DIR, "bins", "protein_annotation", "bakta", "bakta_{mag}", "{mag}.ffn"),
        mag_report = rules.final_mag_datasets.output.report
    output: os.path.join(RESULTS_DIR, "bins", "mag_characteristics", "grodon", "{mag}_grodon_temp10.csv")
    log: os.path.join(RESULTS_DIR, "logs", "grodon_{mag}.log")
    conda: os.path.join(ENV_DIR, "grodon.yaml")
    message: "Running gRodon on each MAG separately"
    shell:
        """(date && Rscript scripts/grodon_script_per_MAG.R \
            {wildcards.mag:q} {input.ffn:q} {input.mag_report:q} {output:q} && date) &> {log:q}"""

def outputs_grodon(wildcards):
    """Generate output paths for gRodon results based on the wildcards."""
    output_paths = [os.path.join(RESULTS_DIR, "bins", "mag_characteristics", "grodon", f"{i}_grodon_temp10.csv") for i in representative_mag_ids()]
    return output_paths

rule global_grodon:
    input: outputs_grodon
    output: os.path.join(RESULTS_DIR, "bins", "mag_characteristics", "grodon", "all_grodon_temp10.csv")
    log: os.path.join(RESULTS_DIR, "logs", "grodon_all.log")
    message: "Global gRodon"
    shell:
        """(date && 
        echo '"MAG","CUBHE","GC","GCdiv","ConsistencyHE","CUB","CPB","FilteredSequences","nHE","dCUB","OGT","d","LowerCI","UpperCI","gRodon_mode"' > {output}
        for f in {input}; do
            tail -n +2 $f
        done >> {output} &&
        date) &> {log}"""
