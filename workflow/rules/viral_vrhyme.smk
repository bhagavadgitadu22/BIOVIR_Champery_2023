# Mapping reads on coassembly with minimap2 for COBRA
rule minimap2_for_vrhyme:
    output: os.path.join(RESULTS_DIR, "viruses", "minimap2", "{time}_{site}_{type}_mapping_for_vrhyme.bam")
    input:
        assembly = os.path.join(RESULTS_DIR, "viruses", "prep_cobra", "viruses", "{time}_{type}_for_COBRA.fna"),
        reads1 = os.path.join(RESULTS_DIR, "cutadapt", "{time}_{site}_{type}_R1_cutadapt.fastq.gz"),
        reads2 = os.path.join(RESULTS_DIR, "cutadapt", "{time}_{site}_{type}_R2_cutadapt.fastq.gz"),
    params:
        reference_bases_dealt_at_once = "16G"
    conda: os.path.join(ENV_DIR, "cobra.yaml")
    threads: config['minimap2']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "{time}_{site}_{type}_mapping_for_vrhyme.log")
    message: "Running minimap2 to prepare vrhyme"
    shell:
        """(date && minimap2 -ax sr -I {params.reference_bases_dealt_at_once} -t {threads} {input.assembly} {input.reads1} {input.reads2} | samtools view -@ {threads} -bS -o {output} && date) &> {log}"""

def coassembly_bam_files_vrhyme(wildcards):
    if (wildcards.time == "T12") or (wildcards.type == "Water"):
        return [os.path.join(RESULTS_DIR, "viruses", "minimap2", wildcards.time+"_S1_"+wildcards.type+"_mapping_for_vrhyme.bam")]
    elif wildcards.time == "T0":
        return [os.path.join(RESULTS_DIR, "viruses", "minimap2", wildcards.time+"_S0_"+wildcards.type+"_mapping_for_vrhyme.bam")]
    elif (wildcards.time == "T7") and (wildcards.type == "Coupon"):
        return [os.path.join(RESULTS_DIR, "viruses", "minimap2", wildcards.time+"_S2_"+wildcards.type+"_mapping_for_vrhyme.bam"),
                os.path.join(RESULTS_DIR, "viruses", "minimap2", wildcards.time+"_S3_"+wildcards.type+"_mapping_for_vrhyme.bam")]
    return [os.path.join(RESULTS_DIR, "viruses", "minimap2", wildcards.time+"_S1_"+wildcards.type+"_mapping_for_vrhyme.bam"),
            os.path.join(RESULTS_DIR, "viruses", "minimap2", wildcards.time+"_S2_"+wildcards.type+"_mapping_for_vrhyme.bam"),
            os.path.join(RESULTS_DIR, "viruses", "minimap2", wildcards.time+"_S3_"+wildcards.type+"_mapping_for_vrhyme.bam")]

rule merge_mappings_for_vrhyme:
    output:
        merged = temp(os.path.join(RESULTS_DIR, "viruses", "minimap2", "{time}_{type}_merged_mapping_for_vrhyme.bam")),
        sorted = os.path.join(RESULTS_DIR, "viruses", "minimap2", "{time}_{type}_sorted_mapping_for_vrhyme.bam"),
    input: coassembly_bam_files_vrhyme
    params:
        reference_bases_dealt_at_once = "16G"
    conda: os.path.join(ENV_DIR, "cobra.yaml")
    threads: config['samtools']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "{time}_{type}_merged_mapping_for_vrhyme.log")
    message: "Running minimap2 to prepare vrhyme"
    shell:
        """(date && samtools merge -@ {threads} {output.merged} {input} &&
        samtools sort -@ {threads} -o {output.sorted} {output.merged} && date) &> {log}"""

# Launch vrhyme using all prepared inputs
rule vrhyme:
    output: directory(os.path.join(RESULTS_DIR, "viruses", "vrhyme", "{coassembly}_vrhyme", "vRhyme_best_bins_fasta")),
    input:
        viral_contigs = os.path.join(RESULTS_DIR, "viruses", "prep_cobra", "viruses", "{coassembly}_for_COBRA.fna"),
        all_mapping = os.path.join(RESULTS_DIR, "viruses", "minimap2", "{coassembly}_sorted_mapping_for_vrhyme.bam")
    conda: os.path.join(ENV_DIR, "vrhyme.yaml")
    threads: config['vrhyme']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "{coassembly}_vrhyme.log")
    message: "Running vRhyme"
    shell:
        """(date && vRhyme -i {input.viral_contigs} -b {input.all_mapping} -t {threads} -o $(dirname {output}) && date) &> {log}"""

rule join_bins_vrhyme:
    output: 
        joined = directory(os.path.join(RESULTS_DIR, "viruses", "vrhyme", "{coassembly}_vrhyme", "vRhyme_joined_bins_fasta")),
        concat = os.path.join(RESULTS_DIR, "viruses", "vrhyme", "{coassembly}_vrhyme", "{coassembly}_vRhyme_joined_bins.fasta"),
    input: os.path.join(RESULTS_DIR, "viruses", "vrhyme", "{coassembly}_vrhyme", "vRhyme_best_bins_fasta"),
    log: os.path.join(RESULTS_DIR, "logs", "{coassembly}_vrhyme_joint.log")
    shell:
        """(date && python scripts/link_bin_sequences.py -i {input} -o {output.joined} &&
        cat {output.joined}/*.fasta > {output.concat} && 
        sed -i 's/>/>{wildcards.coassembly}_/g' {output.concat} && date) &> {log}"""
