rule metawrap_all:
    input: expand(os.path.join(
            RESULTS_DIR, "bins/{assembly}/metawrap", 
            f"metawrap_{config['metawrap']['completeness']}_{config['metawrap']['contamination']}_bins"), 
        assembly=SAMPLES_MAG)

# using a fork of metawrap allowing the use of checkM2: https://github.com/masalgar/metaWRAP
# preparing metawrap
rule install_metawrap_checkm2:
    output:
        source=directory(os.path.join(RESULTS_DIR, "software", "metaWRAP_checkm2"))
    params:
        repository=config["metawrap"]["repository"],
        commit=config["metawrap"]["commit"]
    log: os.path.join(RESULTS_DIR, "logs/metawrap/install_checkm2_fork.log")
    message: "Installing the pinned CheckM2-enabled MetaWRAP fork"
    shell:
        """
        (date &&
        git clone {params.repository} {output.source} &&
        git -C {output.source} checkout {params.commit} &&
        test "$(git -C {output.source} rev-parse --short=7 HEAD)" = "{params.commit}" &&
        date) &> {log}
        """

rule install_metawrap_checkm2_env:
    output:
        checkm2=os.path.join(RESULTS_DIR, "software", "conda-envs", "checkm2-env", "bin", "checkm2"),
        mamba=os.path.join(RESULTS_DIR, "software", "metawrap-tools", "mamba")
    params:
        prefix=os.path.join(RESULTS_DIR, "software", "conda-envs", "checkm2-env"),
        version=config["metawrap"]["checkm2_version"]
    log: os.path.join(RESULTS_DIR, "logs/metawrap/install_checkm2_env.log")
    message: "Creating the named CheckM2 environment required by the MetaWRAP fork"
    shell:
        """
        (date &&
        conda create -y -p {params.prefix} -c conda-forge -c bioconda checkm2={params.version} &&
        mkdir -p $(dirname {output.mamba}) &&
        ln -s "$(command -v conda)" {output.mamba} &&
        {output.checkm2} --help >/dev/null &&
        date) &> {log}
        """

# applying metawrap to refine bins once per sample
# keeping bins within the shared configured quality thresholds
rule metawrap_refinement:
    input:
        metabat=rules.metabat2.output,
        comebin=rules.comebin.output,
        metacat=rules.metacat_bins_only.output.folder,
        metawrap=rules.install_metawrap_checkm2.output.source,
        checkm2=rules.install_metawrap_checkm2_env.output.checkm2,
        mamba=rules.install_metawrap_checkm2_env.output.mamba
    output:
        bins=directory(os.path.join(
            RESULTS_DIR, "bins/{assembly}/metawrap", 
            f"metawrap_{config['metawrap']['completeness']}_{config['metawrap']['contamination']}_bins"))
    params:
        outdir=os.path.join(RESULTS_DIR, "bins/{assembly}/metawrap"),
        completeness=config["metawrap"]["completeness"],
        contamination=config["metawrap"]["contamination"],
        fork_commit=config["metawrap"]["commit"],
        checkm2_db=config["checkm2"]["database"]
    conda: os.path.join(ENV_DIR, "binning_metawrap.yaml")
    threads: config["metawrap"]["threads"]
    log:
        out=os.path.join(RESULTS_DIR, "logs/metawrap/{assembly}.out.log"),
        err=os.path.join(RESULTS_DIR, "logs/metawrap/{assembly}.err.log")
    message: "Refining MetaBAT2, COMEBin and MetaCAT bins with MetaWRAP"
    shell:
        """
        (date &&
        export CHECKM2DB={params.checkm2_db} &&
        export CONDA_ENVS_PATH=$(dirname $(dirname $(dirname {input.checkm2}))) &&
        export PATH={input.metawrap}/bin:$(dirname {input.mamba}):$PATH &&
        test "$(git -C {input.metawrap} rev-parse --short=7 HEAD)" = "{params.fork_commit}" &&
        metawrap bin_refinement -o {params.outdir} -t {threads} \
            -A {input.metabat} -B {input.comebin} -C {input.metacat} \
            -c {params.completeness} -x {params.contamination} &&
        date) 2> {log.err} > {log.out}
        """
