# Phastyle on viruses
rule phastyle_install:
    output: os.path.join(RESULTS_DIR, "software", "phastyle", "phastyle.sif")
    log: os.path.join(RESULTS_DIR, "logs", "phastyle_install.log")
    conda: os.path.join(ENV_DIR, "phastyle.yaml")
    params:
        image=config["phastyle"]["image"],
        cache=os.path.join(RESULTS_DIR, ".apptainer", "cache"),
        tmp=os.path.join(RESULTS_DIR, ".apptainer", "tmp")
    shell:
        """(date && 
        mkdir -p "$(dirname {output:q})" {params.cache:q} {params.tmp:q} &&
        export APPTAINER_CACHEDIR={params.cache:q} &&
        export APPTAINER_TMPDIR={params.tmp:q} &&
        apptainer pull {output:q} docker://{params.image} &&
        date) &> {log:q}"""

# GPU
rule phastyle:
    input: 
        viruses = rules.extract_dereplicated_circular_viral_contigs.output.circular_viruses,
        phastyle_sif = rules.phastyle_install.output,
    output: os.path.join(RESULTS_DIR, "viruses", "viral_characteristics", "phastyle", "output_predictions.tsv")
    log: os.path.join(RESULTS_DIR, "logs", "phastyle_viruses.log")
    conda: os.path.join(ENV_DIR, "phastyle.yaml")
    threads: config['phastyle']['threads']    
    message: "Global host prediction for vMAGs"
    shell:
        """(date && 
        mkdir -p "$(dirname {output:q})" &&
        apptainer exec --nv \
            --bind "$(dirname {input.viruses:q})":/inputs:ro \
            --bind "$(dirname {output:q})":/workspace \
            {input.phastyle_sif:q} \
            python /home/prokbert/PhaStyle/bin/PhaStyle.py --fastain "/inputs/$(basename {input.viruses:q})" \
            --out /workspace/output_predictions.tsv --ftmodel neuralbioinfo/PhaStyle-mini \
            --batch-size 196 &&
        date) &> {log:q}"""
