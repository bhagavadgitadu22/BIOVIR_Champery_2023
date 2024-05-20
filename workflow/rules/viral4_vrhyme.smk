# Mapping all reads on each assembly with minimap2 for vRhyme
rule minimap2_for_vrhyme:
    output:
        sorted = os.path.join(RESULTS_DIR, "bins", "minimap2", "pairs_merged", "{assembly}_vs_{assembly2}_sorted_mapping_for_vrhyme.bam"),
        index = os.path.join(RESULTS_DIR, "bins", "minimap2", "pairs_merged", "{assembly}_vs_{assembly2}_sorted_mapping_for_vrhyme.bam.bai")
    input:
        assembly = os.path.join(RESULTS_DIR, "viruses", "prep_vrhyme", "{assembly}_for_vRhyme.fna"),
        reads1 = os.path.join(RESULTS_DIR, "cutadapt", "{assembly2}_R1_cutadapt.fastq.gz"),
        reads2 = os.path.join(RESULTS_DIR, "cutadapt", "{assembly2}_R2_cutadapt.fastq.gz"),
    params:
        reference_bases_dealt_at_once = "16G"
    conda: os.path.join(ENV_DIR, "cobra.yaml")
    threads: config['minimap2']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "{assembly}_vs_{assembly2}_mapping_for_vrhyme.log")
    message: "Running minimap2 to prepare vrhyme"
    shell:
        """(date &&
        minimap2 -ax sr -I {params.reference_bases_dealt_at_once} -t {threads} {input.assembly} {input.reads1} {input.reads2} | \
        samtools view -@ {threads} -bS |
        samtools sort -@ {threads} -o {output.sorted} && \
        samtools index -@ {threads} -o {output.index} {output.sorted} && date) &> {log}"""

# Launch vrhyme using all prepared inputs
rule vrhyme:
    output: directory(os.path.join(RESULTS_DIR, "viruses", "vrhyme", "{assembly}_vrhyme", "vRhyme_best_bins_fasta")),
    input:
        ass = os.path.join(RESULTS_DIR, "viruses", "prep_vrhyme", "{assembly}_for_vRhyme.fna"),
        bam = expand(os.path.join(RESULTS_DIR, "bins", "minimap2", "pairs_merged", "{{assembly}}_vs_{assembly_2}_sorted_mapping_for_vrhyme.bam"), assembly_2=SAMPLES_VIR)
    conda: os.path.join(ENV_DIR, "vrhyme.yaml")
    threads: config['vrhyme']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "{assembly}_vrhyme.log")
    message: "Running vRhyme"
    shell:
        """(date && rm -r $(dirname {output}) && vRhyme -i {input.ass} -b {input.bam} -t {threads} -o $(dirname {output}) && date) &> {log}"""

rule filter_vrhyme:
    output: directory(os.path.join(RESULTS_DIR, "viruses", "vrhyme", "{assembly}_vrhyme", "vRhyme_filtered_bins_fasta")),
    input: os.path.join(RESULTS_DIR, "viruses", "vrhyme", "{assembly}_vrhyme", "vRhyme_best_bins_fasta"),
    log: os.path.join(RESULTS_DIR, "logs", "{assembly}_vrhyme_filter.log")
    shell:
        """(date && python scripts/remove_redundant_bins.py {input} {output} && date) &> {log}"""

rule join_bins_vrhyme:
    output:
        joined = directory(os.path.join(RESULTS_DIR, "viruses", "vrhyme", "{assembly}_vrhyme", "vRhyme_joined_bins_fasta")),
        concat = os.path.join(RESULTS_DIR, "viruses", "vrhyme", "{assembly}_vrhyme", "{assembly}_vRhyme_joined_bins.fasta"),
    input: os.path.join(RESULTS_DIR, "viruses", "vrhyme", "{assembly}_vrhyme", "vRhyme_filtered_bins_fasta"),
    log: os.path.join(RESULTS_DIR, "logs", "{assembly}_vrhyme_joint.log")
    shell:
        """(date && python scripts/link_bin_sequences.py -i {input} -o {output.joined} &&
        cat {output.joined}/*.fasta > {output.concat} &&
        sed -i 's/>/>{wildcards.assembly}_/g' {output.concat} && date) &> {log}"""
