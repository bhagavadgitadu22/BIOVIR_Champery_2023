rule mags_generation:
    input:
        expand(os.path.join(RESULTS_DIR, "bins/{assembly}/metabat2"), assembly = SAMPLES_MAG),
        expand(os.path.join(RESULTS_DIR, "bins/{assembly}/comebin/comebin_res/comebin_res_bins"), assembly = SAMPLES_MAG),
        expand(os.path.join(RESULTS_DIR, "bins/{assembly}/metacat/bins"), assembly = SAMPLES_MAG)

def get_binning_group(assembly):
    return pairs_dict[assembly]

def get_binning_bams(wildcards):
    return expand(
        os.path.join(RESULTS_DIR, "bins", "minimap2", "pairs_merged", "{{assembly}}_vs_{assembly_2}_sorted_mapping.bam"),
        assembly=[wildcards.assembly],
        assembly_2=get_binning_group(wildcards.assembly),
    )

# Using MetaBAT2, COMEBin and MetaCAT for binning
rule metabat2_mapping:
    output:
        os.path.join(RESULTS_DIR, "bins/{assembly}/{assembly}_metabat_cov.txt")
    input:
        get_binning_bams
    conda:
        os.path.join(ENV_DIR, "binning_meta.yaml")
    threads:
        config["metabat2"]["threads"]
    log:
        out=os.path.join(RESULTS_DIR, "logs/metabat_mapping/{assembly}.out.log"),
        err=os.path.join(RESULTS_DIR, "logs/metabat_mapping/{assembly}.err.log")
    message:
        "Running the first part of metabat2 to estimate the coverage"
    shell:
        "(date && jgi_summarize_bam_contig_depths --outputDepth {output} {input} && date) 2> {log.err} > {log.out}"

rule metabat2:
    output:
        directory(os.path.join(RESULTS_DIR, "bins/{assembly}/metabat2"))
    input:
        contig=rules.filter_length_1000.output,
        cov=rules.metabat2_mapping.output
    conda:
        os.path.join(ENV_DIR, "binning_meta.yaml")
    threads:
        config["metabat2"]["threads"]
    log:
        out=os.path.join(RESULTS_DIR, "logs/metabat2/{assembly}.out.log"),
        err=os.path.join(RESULTS_DIR, "logs/metabat2/{assembly}.err.log")
    message:
        "Running metabat2 to obtain bins"
    shell:
        "(date && metabat2 -i {input.contig} -a {input.cov} -o {output}/metabat -t {threads} && date) 2> {log.err} > {log.out}"

# Second binning tool: COMEBin
rule prepare_comebin_bams:
    output:
        directory(os.path.join(RESULTS_DIR, "bins/{assembly}/comebin_bams"))
    input:
        get_binning_bams
    message:
        "Collecting selected BAMs for COMEBin"
    shell:
        """
        mkdir -p {output}
        for bam in {input}; do
            ln -sf "$(realpath "$bam")" {output}/"$(basename "$bam")"
        done
        """

# GPU
rule comebin:
    output:
        directory(os.path.join(RESULTS_DIR, "bins/{assembly}/comebin/comebin_res/comebin_res_bins"))
    input:
        contig=rules.filter_length_1000.output,
        bamdir=rules.prepare_comebin_bams.output
    conda:
        os.path.join(ENV_DIR, "binning_comebin.yaml")
    threads:
        config["comebin"]["threads"]
    params:
        device=config["comebin"]["device"]
    log:
        out=os.path.join(RESULTS_DIR, "logs/comebin/{assembly}.out.log"),
        err=os.path.join(RESULTS_DIR, "logs/comebin/{assembly}.err.log")
    message:
        "Running comebin to obtain bins"
    shell:
        "(date && run_comebin.sh -d {params.device} -a {input.contig} -p {input.bamdir} -o $(dirname $(dirname {output})) -t {threads} && date) 2> {log.err} > {log.out}"

# Third binning tool: MetaCAT
rule metacat_install:
    output:
        executable=os.path.join(RESULTS_DIR, "software", "metacat", "bin", "MetaCAT")
    params:
        prefix=os.path.join(RESULTS_DIR, "software", "metacat"),
        wheel="https://github.com/liu-congcong/MetaCAT/releases/download/v1.0.6/metacat-1.0.6-py3-none-any.whl",
        cupy="cupy-cuda12x"
    conda:
        os.path.join(ENV_DIR, "binning_metacat.yaml")
    log:
        os.path.join(RESULTS_DIR, "logs", "metacat_install.log")
    message:
        "Installing pinned MetaCAT"
    shell:
        """
        (date &&
        python -m venv {params.prefix} &&
        {params.prefix}/bin/python -m pip install {params.wheel} {params.cupy} &&
        {output.executable} --help > /dev/null &&
        date) &> {log}
        """

rule metacat_cov:
    input:
        metacat=rules.metacat_install.output.executable,
        bams=get_binning_bams
    output:
        os.path.join(RESULTS_DIR, "bins/{assembly}/metacat/{assembly}_metacat.cov")
    conda:
        os.path.join(ENV_DIR, "binning_metacat.yaml")
    log:
        out=os.path.join(RESULTS_DIR, "logs/metacat_cov/{assembly}.out.log"),
        err=os.path.join(RESULTS_DIR, "logs/metacat_cov/{assembly}.err.log")
    threads:
        config["metacat"]["threads"]
    message:
        "Running MetaCAT coverage"
    shell:
        """
        (date &&
        mkdir -p $(dirname {output}) &&
        {input.metacat} coverage -b {input.bams} -ti {threads} -tc {threads} -o {output} &&
        date) 2> {log.err} > {log.out}
        """

rule metacat_seed:
    input:
        metacat=rules.metacat_install.output.executable,
        contig=rules.filter_length_1000.output
    output:
        os.path.join(RESULTS_DIR, "bins/{assembly}/metacat/{assembly}_metacat.seed")
    conda:
        os.path.join(ENV_DIR, "binning_metacat.yaml")
    log:
        out=os.path.join(RESULTS_DIR, "logs/metacat_seed/{assembly}.out.log"),
        err=os.path.join(RESULTS_DIR, "logs/metacat_seed/{assembly}.err.log")
    threads:
        config["metacat"]["threads"]
    message:
        "Running MetaCAT seed"
    shell:
        """
        (date &&
        mkdir -p $(dirname {output}) &&
        {input.metacat} seed -f {input.contig} -o {output} -t {threads} &&
        date) 2> {log.err} > {log.out}
        """

# GPU
rule metacat_cluster:
    input:
        metacat=rules.metacat_install.output.executable,
        contig=rules.filter_length_1000.output,
        seed=rules.metacat_seed.output,
        cov=rules.metacat_cov.output
    output:
        folder=directory(os.path.join(RESULTS_DIR, "bins/{assembly}/metacat/bins"))
    conda:
        os.path.join(ENV_DIR, "binning_metacat.yaml")
    log:
        out=os.path.join(RESULTS_DIR, "logs/metacat_cluster/{assembly}.out.log"),
        err=os.path.join(RESULTS_DIR, "logs/metacat_cluster/{assembly}.err.log")
    threads:
        config["metacat"]["threads"]
    params:
        engine=config["metacat"]["engine"]
    message:
        "Running MetaCAT"
    shell:
        """
        (date &&
        mkdir -p {output.folder} &&
        {input.metacat} cluster -t {threads} \
            -f {input.contig} -s {input.seed} -c {input.cov} \
            -o {output.folder}/{wildcards.assembly}_metacat \
            --swdpgmm-engine {params.engine} &&
        date) 2> {log.err} > {log.out}
        """
