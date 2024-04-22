rule coverage_subset:
    input:
        expand(os.path.join(RESULTS_DIR, "bins", "minimap2", "pairs_merged", "{coassembly}_vs_{coassembly_2}_sorted_mapping.bam.bai"), coassembly = SAMPLES_MAG, coassembly_2 = SAMPLES_MAG)

rule filter_n_reads:
    output:
        out1=temp(os.path.join(RESULTS_DIR, "tempReads", "{sample_2}_sub_R1_cutadapt.fastq.gz")),
        out2=temp(os.path.join(RESULTS_DIR, "tempReads", "{sample_2}_sub_R2_cutadapt.fastq.gz"))
    input:
        reads1=os.path.join(RESULTS_DIR, "cutadapt", "{sample_2}_R1_cutadapt.fastq.gz"),
        reads2=os.path.join(RESULTS_DIR, "cutadapt", "{sample_2}_R2_cutadapt.fastq.gz")
    params: config["filter_n_reads"]["read_p"]
    conda: os.path.join(ENV_DIR, "viral_detection.yaml")
    threads: config["filter_n_reads"]["threads"]
    log: os.path.join(RESULTS_DIR, "logs/mapping/reads_subsampled_{sample_2}.log")
    message: "Subset a proportion X of the reads for each sample.fq.gz pair"
    shell:
        "(date && seqkit sample -j {threads} -p {params} -s 42 -o {output.out1} {input.reads1} && "
        "seqkit sample -j {threads} -p {params} -s 42 -o {output.out2} {input.reads2} && date) &> {log}"

rule filter_length:
    output: os.path.join(RESULTS_DIR, "megahit", "{coassembly}_megahit", "{coassembly}.filtered.renamed.contigs.fa")
    input: os.path.join(RESULTS_DIR, "megahit", "{coassembly}_megahit", "{coassembly}.renamed.contigs.fa")
    conda: os.path.join(ENV_DIR, "viral_detection.yaml")
    threads: config["filter_length"]["threads"]
    log: os.path.join(RESULTS_DIR, "logs/mapping/assembly_subsampled_{coassembly}.log")
    message: "Remove contigs less than 1.5kb"
    shell:
        """(date && seqkit seq -j {threads} --remove-gaps -o {output} -m 1499 {input} && date) &> {log}"""

rule mapping_minimap2_for_binning:
    output:
        os.path.join(RESULTS_DIR, "bins", "minimap2", "pairs_all", "{coassembly}_vs_{sample_2}_mapping.bam")
    input:
        read1=rules.filter_n_reads.output.out1,
        read2=rules.filter_n_reads.output.out2,
        cont=rules.filter_length.output
    threads: config['minimap2']['threads']
    params:
        reference_bases_dealt_at_once = "16G"
    conda: os.path.join(ENV_DIR, "cobra.yaml")
    log: os.path.join(RESULTS_DIR, "logs/mapping/{coassembly}_vs_{sample_2}.log")
    message:
        "Running minimap2 to produce sorted bams"
    shell:
        """(date && minimap2 -ax sr -I {params.reference_bases_dealt_at_once} -t {threads} {input.cont} {input.read1} {input.read2} | samtools view -@ {threads} -bS -o {output} && date) &> {log}"""

def coassembly_bam_files_for_binning(wildcards):
    return [os.path.join(RESULTS_DIR, "bins", "minimap2", "pairs_all", wildcards.coassembly+"_vs_"+wildcards.coassembly_2+"_mapping.bam")]

    if (wildcards.time_2 == "T12") or (wildcards.type_2 == "Water"):
        return [os.path.join(RESULTS_DIR, "bins", "minimap2", "pairs_all", wildcards.coassembly+"_vs_"+wildcards.time_2+"_S1_"+wildcards.type_2+"_mapping.bam")]
    elif wildcards.time_2 == "T0":
        return [os.path.join(RESULTS_DIR, "bins", "minimap2", "pairs_all", wildcards.coassembly+"_vs_"+wildcards.time_2+"_S0_"+wildcards.type_2+"_mapping.bam")]
    elif (wildcards.time_2 == "T7") and (wildcards.type_2 == "Coupon"):
        return [os.path.join(RESULTS_DIR, "bins", "minimap2", "pairs_all", wildcards.coassembly+"_vs_"+wildcards.time_2+"_S2_"+wildcards.type_2+"_mapping.bam"),
                os.path.join(RESULTS_DIR, "bins", "minimap2", "pairs_all", wildcards.coassembly+"_vs_"+wildcards.time_2+"_S3_"+wildcards.type_2+"_mapping.bam")]        
    return [os.path.join(RESULTS_DIR, "bins", "minimap2", "pairs_all", wildcards.coassembly+"_vs_"+wildcards.time_2+"_S1_"+wildcards.type_2+"_mapping.bam"),
            os.path.join(RESULTS_DIR, "bins", "minimap2", "pairs_all", wildcards.coassembly+"_vs_"+wildcards.time_2+"_S2_"+wildcards.type_2+"_mapping.bam"),
            os.path.join(RESULTS_DIR, "bins", "minimap2", "pairs_all", wildcards.coassembly+"_vs_"+wildcards.time_2+"_S3_"+wildcards.type_2+"_mapping.bam")]

rule merge_mappings_for_binning:
    output:
        merged = temp(os.path.join(RESULTS_DIR, "bins", "minimap2", "pairs_merged", "{coassembly}_vs_{coassembly_2}_merged_mapping.bam")),
        sorted = os.path.join(RESULTS_DIR, "bins", "minimap2", "pairs_merged", "{coassembly}_vs_{coassembly_2}_sorted_mapping.bam"),
        index = os.path.join(RESULTS_DIR, "bins", "minimap2", "pairs_merged", "{coassembly}_vs_{coassembly_2}_sorted_mapping.bam.bai")
    input: coassembly_bam_files_for_binning
    params:
        reference_bases_dealt_at_once = "16G"
    conda: os.path.join(ENV_DIR, "cobra.yaml")
    threads: config['samtools']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "{coassembly}_vs_{coassembly_2}_merged_mapping.log")
    message: "Merging minimap2 results for each coassembly"
    shell:
        """(date && samtools merge -@ {threads} {output.merged} {input} &&
        samtools sort -@ {threads} -o {output.sorted} {output.merged} && 
        samtools index -@ {threads} -o {output.index} {output.sorted} && date) &> {log}"""
