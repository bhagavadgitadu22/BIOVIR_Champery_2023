# GLOBAL: filter MAGs based on CheckM2 results
rule filter_checkm2:
    input:
        expand(os.path.join(RESULTS_DIR, "bins/filter_mags.tsv")),
        expand(os.path.join(RESULTS_DIR, "bins/filter_mags/"))
    output:
        touch("status/filter_checkm2.done")

# Checking bin quality
rule db_checkm:
    output: os.path.join(RESULTS_DIR, "dbs", "CheckM2_database", "uniref100.KO.1.dmnd")
    log: os.path.join(RESULTS_DIR, "logs/checkm_db.log")
    conda: os.path.join(ENV_DIR, "binning_drep.yaml")
    message: "Downloading the CheckM database"
    shell:
        """(date && checkm2 database --download --path $(dirname $(dirname {output})) && date) &> {log}"""

rule checkm2:
    output:
        tsv=os.path.join(RESULTS_DIR, "bins/{assembly}/checkm2/quality_report.tsv")
    input:
        bins=rules.dasTool_run.output,
        db=rules.db_checkm.output
    conda: os.path.join(ENV_DIR, "binning_drep.yaml")
    log:
        out=os.path.join(RESULTS_DIR, "logs/{assembly}_checkm2.out.log"),
        err=os.path.join(RESULTS_DIR, "logs/{assembly}_checkm2.err.log")
    threads: config["checkm2"]["threads"]
    params:
        ext=config["checkm2"]["extension"]
    message:
        "Running CheckM2 for directory renamed bins"
    shell:
        "(date && export CHECKM2DB={input.db} && "
        "checkm2 predict --threads {threads} -x {params.ext} --input $(dirname {input.bins})/das_DASTool_bins --output-directory $(dirname {output.tsv}) --force && "
        "date) 2> {log.err} > {log.out}"

# Filtering MAGs based on CheckM2 results
rule get_list_mags:
    input:
        tsv=expand(os.path.join(RESULTS_DIR, "bins/{sample}/checkm2/quality_report.tsv"), sample = SAMPLES_MAG)
    output:
        os.path.join(RESULTS_DIR, "bins/filter_mags.tsv")
    message:
        "Get list of MAGs that are more than 50% complete"
    shell:
        """(date && cat {input.tsv} | perl -pe "s/Name.*\n//g" | awk '$2>=50 {{print}}' | cut -f1 > {output} && date)"""

rule cp_mags:
    input:
        expand(os.path.join(RESULTS_DIR, "bins/{sample}/DasTool/das_DASTool_summary.tsv"), sample = SAMPLES_MAG)
    output:
        temp(directory(os.path.join(RESULTS_DIR, "bins/renamed_mags")))
    message:
        "Copy MAGs from all samples to another folder"
    shell:
        """(date && mkdir {output} && for file in $(dirname {input}); do cp $file/das_DASTool_bins/*fa {output}; done && date)"""

checkpoint get_filtered_mags:
    input:
        list=rules.get_list_mags.output,
        renamed=os.path.join(RESULTS_DIR, "bins/renamed_mags")
    output:
        files=directory(os.path.join(RESULTS_DIR, "bins/filter_mags/"))
    shell:
        """
        mkdir {output.files}
        while read -r line; do cp {input.renamed}/$line.fa {output.files}/$line.fa; done < {input.list}
        """
