rule dereplicate:
    input:
        expand(os.path.join(RESULTS_DIR, "bins/finalBins"))

# Regrouping all MAGs in one folder
rule cp_mags:
    output: directory(os.path.join(RESULTS_DIR, "bins/renamed_mags"))
    input: expand(os.path.join(RESULTS_DIR, "bins/{assembly}/dastool/das_DASTool_summary.tsv"), assembly = SAMPLES_MAG)
    message: "Copy MAGs to another folder"
    shell:
        """(date && mkdir {output} && for file in $(dirname {input}); do cp $file/das_DASTool_bins/*fa {output}; done && date)"""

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
        tsv=os.path.join(RESULTS_DIR, "bins/checkm2/quality_report.tsv")
    input:
        bins=rules.cp_mags.output,
        db=rules.db_checkm.output
    conda: os.path.join(ENV_DIR, "binning_drep.yaml")
    log:
        out=os.path.join(RESULTS_DIR, "logs/checkm2.out.log"),
        err=os.path.join(RESULTS_DIR, "logs/checkm2.err.log")
    threads: config["checkm2"]["threads"]
    params:
        ext=config["checkm2"]["extension"]
    message:
        "Running CheckM2 for directory renamed bins"
    shell:
        "(date && export CHECKM2DB={input.db} && "
        "checkm2 predict --threads {threads} -x {params.ext} --input {input.bins} --output-directory $(dirname {output.tsv}) --force && "
        "date) 2> {log.err} > {log.out}"

# Dereplication using CheckM results
rule dRep_prepare:
    output:
        final=os.path.join(RESULTS_DIR, "bins/checkm2BeforedRep.tsv"),
        temp=temp(os.path.join(RESULTS_DIR, "bins/checkm2_temp.tsv"))
    input:
        checkm=rules.checkm2.output.tsv
    message:
        "Adjusting CheckM output for input to dRep"
    shell:
        """
        cat {input.checkm} | sed '/^Name/d' | awk '{{print $1".fa,"$2","$3}}' > {output.temp} &&
        (echo "genome,completeness,contamination" && cat {output.temp}) > {output.final}
        """

rule dRep:
    output:
        temp=directory(os.path.join(RESULTS_DIR, "bins/dRep/dereplicated_genomes")),
        final=directory(os.path.join(RESULTS_DIR, "bins/finalBins"))
    input:
        bins=rules.checkm2.input.bins,
        check=os.path.join(RESULTS_DIR, "bins/checkm2BeforedRep.tsv")
    conda:
        os.path.join(ENV_DIR, "binning_drep.yaml")
    log:
        out=os.path.join(RESULTS_DIR, "logs/drep/drep.out.log"),
        err=os.path.join(RESULTS_DIR, "logs/drep/drep.err.log")
    params:
        comp=config["dRep"]["comp"],
        cont=config["dRep"]["cont"]
    threads:
        config["dRep"]["threads"]
    message:
        "Running dRep on all MAGs"
    shell:
        "(date && "
        "dRep dereplicate $(dirname {output.temp}) -p {threads} -comp {params.comp} -con {params.cont} --genomeInfo {input.check} -g {input.bins}/*fa -d && "
        "cp -r {output.temp} {output.final} && date) 2> {log.err} > {log.out}"

rule statistics_mags:
    output: os.path.join(RESULTS_DIR, "statistics", "statistics_mags_checkm2BeforedRep.tsv")
    input: os.path.join(RESULTS_DIR, "bins", "checkm2BeforedRep.tsv")
    params:
        comp=config["dRep"]["comp"],
        cont=config["dRep"]["cont"]
    shell:
        """awk -F "," '$2>={params.comp} {input} | awk -F "," $3<={params.cont}' > {output}"""

# Concatenating MAGs
checkpoint merge_contigs_mags:
    output: directory(os.path.join(RESULTS_DIR, "bins/finalMergedBins"))
    input: os.path.join(RESULTS_DIR, "bins/finalBins")
    log: os.path.join(RESULTS_DIR, "logs/merge_contigs_mags.log")
    shell:
        """(date && mkdir -p {output} &&
        for f in $(ls {input}); do python scripts/merging_contigs.py {input}/$f {output}/$(basename $f); done && 
        date) &> {log}"""

rule concatenate_mags:
    output: os.path.join(RESULTS_DIR, "bins", "concat_mags.fa")
    input: os.path.join(RESULTS_DIR, "bins", "finalMergedBins")
    message: "Concatenating all dereplicated MAGS"
    shell:
        """cat {input} > {output}"""
