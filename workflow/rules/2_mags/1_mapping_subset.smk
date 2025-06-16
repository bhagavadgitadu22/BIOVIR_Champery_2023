rule coverage_subset:
    input:
        expand(os.path.join(RESULTS_DIR, "bins", "minimap2", "pairs_merged", "{assembly}_vs_{assembly_2}_sorted_mapping.bam.bai"), assembly = SAMPLES_MAG, assembly_2 = SAMPLES_MAG)

rule filter_n_reads_all:
    input:
        expand(os.path.join(RESULTS_DIR, "tempReads", "{assembly2}_sub_R1_cutadapt.fastq.gz"), assembly2 = SAMPLES_MAG),
        expand(os.path.join(RESULTS_DIR, "tempReads", "{assembly2}_sub_R2_cutadapt.fastq.gz"), assembly2 = SAMPLES_MAG)

rule filter_n_reads:
    output:
        out1=os.path.join(RESULTS_DIR, "tempReads", "{assembly2}_sub_R1_cutadapt.fastq.gz"),
        out2=os.path.join(RESULTS_DIR, "tempReads", "{assembly2}_sub_R2_cutadapt.fastq.gz")
    input:
        reads1=os.path.join(RESULTS_DIR, "cutadapt", "{assembly2}_R1_cutadapt.fastq.gz"),
        reads2=os.path.join(RESULTS_DIR, "cutadapt", "{assembly2}_R2_cutadapt.fastq.gz")
    params: 
        read_prop = config["filter_n_reads"]["read_proportion"],
    conda: os.path.join(ENV_DIR, "viral_detection.yaml")
    threads: config["filter_n_reads"]["threads"]
    log: os.path.join(RESULTS_DIR, "logs/mapping/reads_subsampled_{assembly2}.log")
    message: "Subset a proportion X of the reads for each sample.fq.gz pair"
    shell:
        "(date && \
        seqkit sample -j {threads} -p {params.read_prop} -s 42 -o {output.out1} {input.reads1} && \
        seqkit sample -j {threads} -p {params.read_prop} -s 42 -o {output.out2} {input.reads2} && \
        date) &> {log}"

rule filter_length:
    output: os.path.join(RESULTS_DIR, "megahit", "{assembly}_megahit", "{assembly}.filtered.renamed.contigs.fa")
    input: os.path.join(RESULTS_DIR, "megahit", "{assembly}_megahit", "{assembly}.renamed.contigs.fa")
    conda: os.path.join(ENV_DIR, "viral_detection.yaml")
    threads: config["filter_length"]["threads"]
    log: os.path.join(RESULTS_DIR, "logs/mapping/assembly_subsampled_{assembly}.log")
    message: "Remove contigs less than 1.5kb"
    shell:
        """(date && seqkit seq -j {threads} --remove-gaps -o {output} -m 1499 {input} && date) &> {log}"""

rule mapping_minimap2_for_binning:
    output:
        sorted = os.path.join(RESULTS_DIR, "bins", "minimap2", "pairs_merged", "{assembly}_vs_{assembly2}_sorted_mapping.bam"),
        index = os.path.join(RESULTS_DIR, "bins", "minimap2", "pairs_merged", "{assembly}_vs_{assembly2}_sorted_mapping.bam.bai")
    input:
        read1=rules.filter_n_reads.output.out1,
        read2=rules.filter_n_reads.output.out2,
        cont=rules.filter_length.output
    threads: config['minimap2']['threads']
    params:
        reference_bases_dealt_at_once = "16G"
    conda: os.path.join(ENV_DIR, "cobra.yaml")
    log: os.path.join(RESULTS_DIR, "logs/mapping/{assembly}_vs_{assembly2}.log")
    message:
        "Running minimap2 to produce sorted bams"
    shell:
        """(date && 
        minimap2 -ax sr -I {params.reference_bases_dealt_at_once} -t {threads} {input.cont} {input.read1} {input.read2} | \
        samtools view -@ {threads} -bS | \
        samtools sort -@ {threads} -o {output.sorted} && \
        samtools index -@ {threads} -o {output.index} {output.sorted} && date) &> {log}"""
