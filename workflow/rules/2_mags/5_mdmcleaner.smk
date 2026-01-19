# GLOBAL: Snakefile to run MDMcleaner on each MAG
rule mdmcleaner_all:
    input:
        os.path.join(RESULTS_DIR, "bins/mags_before_drep/MDMCleaner.done")
    output:
        touch("status/mdmcleaner.done")

# MDMcleaner database and config file
rule mdmcleaner_db:
    output:
        db=os.path.join(DATABASES_DIR, "MDMcleaner/"),
        conf=os.path.join(DATABASES_DIR, "mdmcleaner.config")
    log:
        os.path.join(RESULTS_DIR, "logs/mdmcleaner_db.log")
    conda:
        os.path.join(ENV_DIR, "mdmcleaner.yaml")
    message:
        "Downloading the MDMCleanerDB and create the config file"
    shell:
        "(date && mdmcleaner makedb -o {output.db} && "
        "mdmcleaner set_configs -s local --db {output.db} && "
        "mv mdmcleaner.config {output.conf} &> {log} && "
        "date) &> {log}"

# MDMcleaner run
rule mdmcleaner:
    output:
        out=directory(os.path.join(RESULTS_DIR, "bins/MDMcleaner/{magsT}")),
        done=os.path.join(RESULTS_DIR, "bins/MDMcleaner/{magsT}.done"),
        renamed=os.path.join(RESULTS_DIR, "bins/mags_before_drep/{magsT}.fa.gz"),
        final=os.path.join(RESULTS_DIR, "bins/mags_before_drep/{magsT}.fa")
    input:
        file=rules.cp_mags.output,
        config=rules.mdmcleaner_db.output.conf
    threads:
        config["mdmcleaner"]["threads"]
    params:
        final=os.path.join(RESULTS_DIR, "bins/MDMcleaner/{magsT}/{magsT}/{magsT}_filtered_kept_contigs.fa.gz"),
        prefix="{magsT}"
    conda:
        os.path.join(ENV_DIR, "mdmcleaner.yaml")
    log:
        out=os.path.join(RESULTS_DIR, "logs/mdmcleaner/{magsT}.out.log"),
        err=os.path.join(RESULTS_DIR, "logs/mdmcleaner/{magsT}.err.log")
    message:
        "Running MDMCleaner"
    shell:
        """
        (date && mdmcleaner clean -i {input.file} -o {output.out} -c {input.config} -t {threads} --fast_run &&
        if [[ -f {params.final} ]] ; then
            touch {output.done}
        fi && 
        rename.sh in={params.final} out={output.renamed} prefix={params.prefix} ignorejunk=t && 
        gunzip -c {output.renamed} > {output.final} &&
        date) 2> {log.err} > {log.out}
        """

def get_file_names(wildcards):
    ck_output = checkpoints.get_filtered_mags.get(**wildcards).output[0]
    return expand(os.path.join(RESULTS_DIR,"bins/mags_before_drep/{magsT}.fa"),
        magsT=glob_wildcards(os.path.join(ck_output, '{magsT}.fa')).magsT)

rule check_rename:
    input:
        get_file_names
    output:
        os.path.join(RESULTS_DIR, "bins/mags_before_drep/MDMCleaner.done")
    shell:
        "(date && echo {input} > {output} && date)"
