rule mapping_minimap2_for_binning:
    output:
        sorted = os.path.join(RESULTS_DIR, "bins", "minimap2", "pairs_merged", "{assembly}_vs_{assembly2}_sorted_mapping.bam"),
        index = os.path.join(RESULTS_DIR, "bins", "minimap2", "pairs_merged", "{assembly}_vs_{assembly2}_sorted_mapping.bam.bai")
    input:
        read1=os.path.join(RESULTS_DIR, "cutadapt", "{assembly2}_R1_cutadapt.fastq.gz"),
        read2=os.path.join(RESULTS_DIR, "cutadapt", "{assembly2}_R2_cutadapt.fastq.gz"),
        cont=rules.filter_length_1000.output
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
