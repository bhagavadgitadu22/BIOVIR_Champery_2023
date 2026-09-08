# Phastyle on viruses
rule phastyle_install:
    output: os.path.join(RESULTS_DIR, "phastyle.sif")
    log: os.path.join(RESULTS_DIR, "logs", "phastyle_install.log")
    conda: os.path.join(ENV_DIR, "phastyle.yaml")
    shell:
        """(date && 
        mkdir -p "$(dirname {output:q})" &&
        apptainer pull {output:q} docker://obalasz/phastyle:latest &&
        date) &> {log}"""

# GPU
rule phastyle:
    output: os.path.join(RESULTS_DIR, "viruses", "final_set_virus", "phastyle", "output_predictions.tsv")
    input: 
        viruses = rules.fix_circular_viral_contigs.output.corrected,
        phastyle_sif = rules.phastyle_install.output,
    log: os.path.join(RESULTS_DIR, "logs", "phastyle_viruses.log")
    conda: os.path.join(ENV_DIR, "phastyle.yaml")
    threads: config['phastyle']['threads']    
    message: "Global host prediction for vMAGs"
    shell:
        """(date && 
        mkdir -p "$(dirname {output:q})" &&
        apptainer exec --nv --bind "$(dirname {input.viruses:q})":/inputs:ro --bind "$(dirname {output:q})":/workspace {input.phastyle_sif:q} \
        python PhaStyle/bin/PhaStyle.py --fastain "/inputs/$(basename {input.viruses:q})" --out /workspace/output_predictions.tsv --ftmodel neuralbioinfo/PhaStyle-mini --batch-size 196 &&
        date) &> {log}"""
