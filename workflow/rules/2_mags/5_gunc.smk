rule gunc_run:
    output:
        report=os.path.join(
            RESULTS_DIR,
            "bins/qc/gunc/GUNC."
            + os.path.basename(config["gunc"]["database"].rstrip("/"))
            + ".maxCSS_level.tsv",
        )
    input:
        bins=rules.collect_all_checkm2_bins.output.bins
    params:
        db=config["gunc"]["database"]
    conda:
        os.path.join(ENV_DIR, "binning_gunc.yaml")
    threads:
        config["gunc"]["threads"]
    log:
        out=os.path.join(RESULTS_DIR, "logs/gunc/run.out.log"),
        err=os.path.join(RESULTS_DIR, "logs/gunc/run.err.log")
    message:
        "Checking CheckM2-passing MAGs for chimerism with GUNC"
    shell:
        """
        (date &&
        db_file=$(find {params.db} -type f -name '*.dmnd' -print -quit) &&
        test -n "$db_file" &&
        gunc run --input_dir {input.bins} --file_suffix .fa --out_dir $(dirname {output.report}) --db_file "$db_file" --threads {threads} &&
        date) 2> {log.err} > {log.out}
        """
