rule mags_generation:
    input:
        expand(os.path.join(RESULTS_DIR, "bins/{assembly}/metabat2"), assembly = SAMPLES_MAG),
        expand(os.path.join(RESULTS_DIR, "bins/{assembly}/comebin"), assembly = SAMPLES_MAG),
        expand(os.path.join(RESULTS_DIR, "bins/{assembly}/binny"), assembly = SAMPLES_MAG)

def get_binning_group(assembly):
    return pairs_dict[assembly]

def get_binning_bams(wildcards):
    return expand(
        os.path.join(RESULTS_DIR, "bins", "minimap2", "pairs_merged", "{{assembly}}_vs_{assembly_2}_sorted_mapping.bam"),
        assembly=[wildcards.assembly],
        assembly_2=get_binning_group(wildcards.assembly),
    )

# Using MetaBAT2, COMEBin and Binny for binning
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

rule comebin:
    output:
        directory(os.path.join(RESULTS_DIR, "bins/{assembly}/comebin"))
    input:
        contig=rules.filter_length_1000.output,
        bamdir=rules.prepare_comebin_bams.output
    conda:
        os.path.join(ENV_DIR, "binning_comebin.yaml")
    threads:
        config["comebin"]["threads"]
    log:
        out=os.path.join(RESULTS_DIR, "logs/comebin/{assembly}.out.log"),
        err=os.path.join(RESULTS_DIR, "logs/comebin/{assembly}.err.log")
    message:
        "Running comebin to obtain bins"
    shell:
        "(date && run_comebin.sh -a {input.contig} -p {input.bamdir} -o {output} -t {threads} && date) 2> {log.err} > {log.out}"

# Third binning tool: Binny. The JGI table retains one depth column per
# selected sample, so Binny and MetaBAT2 use exactly the same multi-coverage.
rule binny_depth:
    output:
        os.path.join(RESULTS_DIR, "bins/{assembly}/{assembly}_binny_depth.tsv")
    input:
        rules.metabat2_mapping.output
    message:
        "Converting JGI depth output to Binny's multi-sample depth table"
    shell:
        """
        awk 'BEGIN {{OFS="\t"}} {{
            printf "%s", $1
            for (i=4; i<=NF; i+=2) printf OFS "%s", $i
            print ""
        }}' {input} > {output}
        """

rule binny:
    output:
        directory(os.path.join(RESULTS_DIR, "bins/{assembly}/binny"))
    input:
        contig=rules.filter_length_1000.output,
        depth=rules.binny_depth.output
    params:
        tmp=os.path.join(RESULTS_DIR, "bins/{assembly}/binny_tmp"),
        db=config["binny"]["database"],
        mem_per_core=config["binny"]["mem_per_core_gb"]
    conda:
        os.path.join(ENV_DIR, "binning_meta.yaml")
    threads:
        config["binny"]["threads"]
    log:
        out=os.path.join(RESULTS_DIR, "logs/binny/{assembly}.out.log"),
        err=os.path.join(RESULTS_DIR, "logs/binny/{assembly}.err.log")
    message:
        "Running Binny with multi-sample contig coverage"
    shell:
        """
        (date &&
        mkdir -p {params.tmp} &&
        binny --assembly {input.contig} \
            --contig_depth {input.depth} \
            --outputdir {output} \
            --sample {wildcards.assembly} \
            --tmp_dir {params.tmp} \
            --db_path {params.db} \
            --coassembly_mode off \
            --normal_mem_per_core_gb {params.mem_per_core} \
            --threads {threads} &&
        date) 2> {log.err} > {log.out}
        """
