# Mapping reads to MAGs
def choose_input_file(wildcards):
    if wildcards.kingdom == "bins":
        return checkpoints.combined_mag_inventory.get().output.bins
    elif wildcards.kingdom == "viruses":
        return rules.extract_dereplicated_circular_viral_contigs.output.circular_viruses

rule thebigbam_mapping:
    input:
        assembly = choose_input_file,
        read1 = os.path.join(RESULTS_DIR, "cutadapt", "{assembly}_R1_cutadapt.fastq.gz"),
        read2 = os.path.join(RESULTS_DIR, "cutadapt", "{assembly}_R2_cutadapt.fastq.gz")
    output: 
        bam = os.path.join(RESULTS_DIR, "{kingdom}", "minimap2", "thebigbam", "{assembly}.bam"),
        bai = os.path.join(RESULTS_DIR, "{kingdom}", "minimap2", "thebigbam", "{assembly}.bam.bai")
    params:
        reference_bases_dealt_at_once = "16G",
        min_read_identity = config['coverm']['min_read_identity'],
        min_read_coverage = config['coverm']['min_read_coverage'],
        circular = lambda wildcards: "--circular" if "viruses" in wildcards.kingdom else ""
    conda: os.path.join(ENV_DIR, "thebigbam.yaml")
    threads: config['minimap2']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "{assembly}_mapping_for_coverage_{kingdom}.log")
    message: "Running minimap2 to calculate coverage"
    shell:
        """(date &&
        thebigbam mapping-per-sample -t {threads} \
            -r1 {input.read1:q} -r2 {input.read2:q} -a {input.assembly:q} \
            --min-read-percent-identity {params.min_read_identity} \
            --min-read-aligned-percent {params.min_read_coverage} \
            {params.circular} -o {output.bam:q} &&
        date) &> {log}"""

rule thebigbam_mapping_mag:
    input: expand(os.path.join(RESULTS_DIR, "bins", "minimap2", "thebigbam", "{assembly}.bam"), assembly=SAMPLES)

rule thebigbam_mapping_viruses:
    input: expand(os.path.join(RESULTS_DIR, "viruses", "minimap2", "thebigbam", "{assembly}.bam"), assembly=SAMPLES)

rule thebigbam_calculate:
    input:
        annotation = lambda wildcards: rules.combined_viral_annotations.output if "viruses" in wildcards.kingdom else rules.combine_mag_annotations.output,
        bam = expand(os.path.join(RESULTS_DIR, "{{kingdom}}", "minimap2", "thebigbam", "{assembly}.bam"), assembly=SAMPLES),
        bai = expand(os.path.join(RESULTS_DIR, "{{kingdom}}", "minimap2", "thebigbam", "{assembly}.bam.bai"), assembly=SAMPLES)
    output:
        db = os.path.join(RESULTS_DIR, "{kingdom}", "thebigbam", "thebigbam_{kingdom}.db")
    params:
        bam_dir = os.path.join(RESULTS_DIR, "{kingdom}", "minimap2", "thebigbam"),
        modules = lambda wildcards: "phagetermini" if "viruses" in wildcards.kingdom else "",
        view = lambda wildcards: "contig" if "viruses" in wildcards.kingdom else "mag",
        min_aligned_fraction = lambda wildcards: "" if "viruses" in wildcards.kingdom else "--min_aligned_fraction 10",
        blast = lambda wildcards: "--blast all" if "viruses" in wildcards.kingdom else "",
    conda: os.path.join(ENV_DIR, "thebigbam.yaml")
    threads: config['thebigbam_calculate']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "thebigbam_calculate_for_{kingdom}.log")
    shell:
        """(date &&
        thebigbam calculate -t {threads} -b {params.bam_dir:q} -g {input.annotation:q} -o {output.db:q} --diagnose \
            -m coverage,misalignment,pairedreads,{params.modules} --view {params.view} {params.min_aligned_fraction} {params.blast} &&
        date) &> {log}"""

rule thebigbam_export:
    input:
        db = rules.thebigbam_calculate.output.db
    output: os.path.join(RESULTS_DIR, "{kingdom}", "thebigbam", "thebigbam_trimmed_mean_coverage_for_{kingdom}.tsv")
    params:
        metric = "Coverage_trimmed_mean",
        view = lambda wildcards: "contig" if "viruses" in wildcards.kingdom else "mag",
    conda: os.path.join(ENV_DIR, "thebigbam.yaml")
    threads: config['thebigbam_mapping']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "thebigbam_trimmed_mean_coverage_for_{kingdom}.log")
    shell:
        """(date && thebigbam export -d {input.db} --metric {params.metric} -o {output} --view {params.view} && date) &> {log}"""
