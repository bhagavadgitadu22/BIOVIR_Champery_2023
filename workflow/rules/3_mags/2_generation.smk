rule mags_generation:
    input:
        expand(os.path.join(RESULTS_DIR, "bins/{assembly}/metabat2"), assembly = SAMPLES_MAG),
        expand(os.path.join(RESULTS_DIR, "bins/{assembly}/comebin/comebin_res/comebin_res_bins"), assembly = SAMPLES_MAG),
        expand(os.path.join(RESULTS_DIR, "bins/{assembly}/metacat/bins"), assembly = SAMPLES_MAG)

def get_binning_bams(wildcards):
    return expand(
        os.path.join(RESULTS_DIR, "bins", "minimap2", "pairs_merged", "{{assembly}}_vs_{assembly_2}_sorted_mapping.bam"),
        assembly=[wildcards.assembly], assembly_2=get_binning_group(wildcards.assembly),
    )

# Using MetaBAT2, COMEBin and MetaCAT for binning
rule metabat2_mapping:
    input: get_binning_bams
    output: os.path.join(RESULTS_DIR, "bins/{assembly}/{assembly}_metabat_cov.txt")
    conda: os.path.join(ENV_DIR, "binning_metabat2.yaml")
    threads: config["metabat2"]["threads"]
    log:
        out=os.path.join(RESULTS_DIR, "logs/metabat_mapping/{assembly}.out.log"),
        err=os.path.join(RESULTS_DIR, "logs/metabat_mapping/{assembly}.err.log")
    message: "Running the first part of metabat2 to estimate the coverage"
    shell:
        "(date && jgi_summarize_bam_contig_depths --outputDepth {output} {input} && date) 2> {log.err} > {log.out}"

rule metabat2:
    input:
        contig=rules.filter_length_1000.output,
        cov=rules.metabat2_mapping.output
    output: directory(os.path.join(RESULTS_DIR, "bins/{assembly}/metabat2"))
    conda: os.path.join(ENV_DIR, "binning_metabat2.yaml")
    threads: config["metabat2"]["threads"]
    log:
        out=os.path.join(RESULTS_DIR, "logs/metabat2/{assembly}.out.log"),
        err=os.path.join(RESULTS_DIR, "logs/metabat2/{assembly}.err.log")
    message: "Running metabat2 to obtain bins"
    shell:
        "(date && metabat2 -i {input.contig} -a {input.cov} -o {output}/metabat -t {threads} && date) 2> {log.err} > {log.out}"

# Second binning tool: COMEBin
rule prepare_comebin_bams:
    input: get_binning_bams
    output: directory(os.path.join(RESULTS_DIR, "bins/{assembly}/comebin_bams"))
    message: "Collecting selected BAMs for COMEBin"
    shell:
        """
        mkdir -p {output}
        for bam in {input}; do ln -sf "$(realpath "$bam")" {output}/"$(basename "$bam")"; done
        """

rule prepare_all_comebin_bams:
    input: expand(os.path.join(RESULTS_DIR, "bins/{assembly}/comebin_bams"), assembly = SAMPLES_MAG)

rule comebin:
    input:
        contig=rules.filter_length_1000.output,
        bamdir=rules.prepare_comebin_bams.output
    output: directory(os.path.join(RESULTS_DIR, "bins/{assembly}/comebin/comebin_res/comebin_res_bins"))
    conda: os.path.join(ENV_DIR, "binning_comebin.yaml")
    threads: config["comebin"]["threads"]
    params:
        device=config["comebin"]["device"],
        output_dir=os.path.join(RESULTS_DIR, "bins/{assembly}/comebin")
    log:
        out=os.path.join(RESULTS_DIR, "logs/comebin/{assembly}.out.log"),
        err=os.path.join(RESULTS_DIR, "logs/comebin/{assembly}.err.log")
    message: "Running COMEBin to obtain bins on CPU"
    shell:
        """
        (date &&
        run_comebin.sh -d {params.device:q} -a {input.contig:q} -p {input.bamdir:q} -o {params.output_dir:q} -t {threads} &&
        date) 2> {log.err} > {log.out}
        """

# Third binning tool: MetaCAT
rule metacat_cov:
    input:
        bams=get_binning_bams
    output: os.path.join(RESULTS_DIR, "bins/{assembly}/metacat/{assembly}_metacat.cov")
    conda: os.path.join(ENV_DIR, "binning_metacat.yaml")
    log:
        out=os.path.join(RESULTS_DIR, "logs/metacat_cov/{assembly}.out.log"),
        err=os.path.join(RESULTS_DIR, "logs/metacat_cov/{assembly}.err.log")
    threads: config["metacat"]["threads"]
    message: "Running MetaCAT coverage"
    shell:
        """
        (date &&
        mkdir -p $(dirname {output}) &&
        MetaCAT coverage -b {input.bams} -ti {threads} -tc {threads} -o {output} &&
        date) 2> {log.err} > {log.out}
        """

rule metacat_seed:
    input:
        contig=rules.filter_length_1000.output
    output: os.path.join(RESULTS_DIR, "bins/{assembly}/metacat/{assembly}_metacat.seed")
    conda: os.path.join(ENV_DIR, "binning_metacat.yaml")
    log:
        out=os.path.join(RESULTS_DIR, "logs/metacat_seed/{assembly}.out.log"),
        err=os.path.join(RESULTS_DIR, "logs/metacat_seed/{assembly}.err.log")
    threads: config["metacat"]["threads"]
    message: "Running MetaCAT seed"
    shell:
        """
        (date &&
        mkdir -p $(dirname {output}) &&
        MetaCAT seed -f {input.contig} -o {output} -t {threads} &&
        date) 2> {log.err} > {log.out}
        """

# CPU
rule metacat_cluster:
    input:
        contig=rules.filter_length_1000.output,
        seed=rules.metacat_seed.output,
        cov=rules.metacat_cov.output
    output:
        folder=directory(os.path.join(RESULTS_DIR, "bins/{assembly}/metacat/bins"))
    params:
        engine=config["metacat"]["engine"]
    conda: os.path.join(ENV_DIR, "binning_metacat.yaml")
    log:
        out=os.path.join(RESULTS_DIR, "logs/metacat_cluster/{assembly}.out.log"),
        err=os.path.join(RESULTS_DIR, "logs/metacat_cluster/{assembly}.err.log")
    threads: config["metacat"]["threads"]
    message: "Running MetaCAT"
    shell:
        """
        (date &&
        mkdir -p {output.folder} &&
        MetaCAT cluster -t {threads} \
            -f {input.contig} -s {input.seed} -c {input.cov} \
            -o {output.folder}/{wildcards.assembly}_metacat \
            --swdpgmm-engine {params.engine} &&
        date) 2> {log.err} > {log.out}
        """

# MetaWRAP treats every input file as a bin, including MetaCAT's mapping table.
rule metacat_bins_only:
    input:
        folder=rules.metacat_cluster.output.folder
    output:
        folder=directory(os.path.join(RESULTS_DIR, "bins/{assembly}/metacat/bins_only"))
    message: "Staging MetaCAT FASTA bins for refinement"
    run:
        import shutil
        from pathlib import Path

        destination = Path(output.folder)
        if destination.exists():
            shutil.rmtree(destination)
        destination.mkdir(parents=True)
        for source in sorted(Path(input.folder).iterdir()):
            if source.is_file() and source.suffix.lower() in (".fa", ".fasta"):
                target = destination / source.name
                # Hard links retain the file size expected by MetaWRAP's stat call.
                try:
                    os.link(source.resolve(), target)
                except OSError:
                    shutil.copy2(source, target)

# Report on binner performance
rule bins_per_sample:
    input:
        contigs=expand(rules.filter_length_1000.output, assembly=SAMPLES_MAG),
        metabat2=expand(rules.metabat2.output, assembly=SAMPLES_MAG),
        metacat=expand(rules.metacat_cluster.output.folder, assembly=SAMPLES_MAG),
        comebin=expand(rules.comebin.output, assembly=SAMPLES_MAG)
    output:
        os.path.join(RESULTS_DIR, "bins/qc/pre_metawrap/bins_found_per_binner_before_metawrap.tsv")
    params:
        samples=SAMPLES_MAG
    message: "Summarizing assembly bases and bin counts per sample"
    run:
        import csv
        from pathlib import Path

        def count_bins(folder):
            return sum(
                path.is_file() and path.suffix.lower() in (".fa", ".fasta", ".fna")
                for path in Path(folder).iterdir()
            )

        Path(output[0]).parent.mkdir(parents=True, exist_ok=True)
        with open(output[0], "w", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow([
                "Sample", "Total_bp_considered", "Metabat2_bins",
                "Metacat_bins", "Comebin_bins",
            ])
            for sample, contigs, metabat2, metacat, comebin in zip(
                params.samples, input.contigs, input.metabat2, input.metacat, input.comebin
            ):
                # Count all bases supplied to the binners, including unbinned contigs.
                with open(contigs) as fasta:
                    total_bp = sum(
                        len("".join(line.split())) for line in fasta
                        if not line.startswith(">")
                    )
                writer.writerow([
                    sample, total_bp, count_bins(metabat2),
                    count_bins(metacat), count_bins(comebin),
                ])
