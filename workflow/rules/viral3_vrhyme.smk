# Merge COBRA results per type of sample for further binning with vRhyme
rule concat_viruses_cobra_biofilm:
    output: 
        all_bio = os.path.join(RESULTS_DIR, "viruses", "prep_vrhyme", "viruses_Biofilm_post_cobra.fna"),
        all_wat = os.path.join(RESULTS_DIR, "viruses", "prep_vrhyme", "viruses_Water_post_cobra.fna"),
    input: 
        ass_bio = expand(os.path.join(RESULTS_DIR, "viruses", "cobra", "{sample}_cobra", "COBRA_joining_summary.txt"), sample=SAMPLES_BIO),
        ass_wat = expand(os.path.join(RESULTS_DIR, "viruses", "cobra", "{sample}_cobra", "COBRA_joining_summary.txt"), sample=SAMPLES_WAT),
    shell:
        """
        mkdir -p $(dirname {output});

        for dir in $(dirname {input.ass_bio}); do
            cat $dir/COBRA_category_i_self_circular.fasta;
            cat $dir/COBRA_category_ii-a_extended_circular_unique.fasta;
            cat $dir/COBRA_category_ii-b_extended_partial_unique.fasta;
            cat $dir/COBRA_category_ii-c_extended_failed.fasta;
        done > {output.ass_bio}

        for dir in $(dirname {input.ass_wat}); do
            cat $dir/COBRA_category_i_self_circular.fasta;
            cat $dir/COBRA_category_ii-a_extended_circular_unique.fasta;
            cat $dir/COBRA_category_ii-b_extended_partial_unique.fasta;
            cat $dir/COBRA_category_ii-c_extended_failed.fasta;
        done > {output.ass_wat}
        """

# Mapping reads on coassembly with minimap2 for COBRA
rule minimap2_for_vrhyme:
    output: os.path.join(RESULTS_DIR, "viruses", "minimap2", "{time}_{site}_{type}_mapping_for_vrhyme.bam")
    input:
        assembly = os.path.join(RESULTS_DIR, "viruses", "prep_vrhyme", "viruses_{type}_post_cobra.fna"),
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

rule merge_mappings_for_vrhyme:
    output:
        merged_bio = temp(os.path.join(RESULTS_DIR, "viruses", "minimap2", "Biofilm_merged_mapping_for_vrhyme.bam")),
        sorted_bio = os.path.join(RESULTS_DIR, "viruses", "minimap2", "Biofilm_sorted_mapping_for_vrhyme.bam"),
        merged_wat = temp(os.path.join(RESULTS_DIR, "viruses", "minimap2", "Water_merged_mapping_for_vrhyme.bam")),
        sorted_wat = os.path.join(RESULTS_DIR, "viruses", "minimap2", "Water_sorted_mapping_for_vrhyme.bam"),
    input:
        ass_bio = expand(os.path.join(RESULTS_DIR, "viruses", "cobra", "{sample}_cobra", "COBRA_joining_summary.txt"), sample=SAMPLES_BIO),
        ass_wat = expand(os.path.join(RESULTS_DIR, "viruses", "cobra", "{sample}_cobra", "COBRA_joining_summary.txt"), sample=SAMPLES_WAT),
    params:
        reference_bases_dealt_at_once = "16G"
    conda: os.path.join(ENV_DIR, "cobra.yaml")
    threads: config['samtools']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "merged_mapping_for_vrhyme.log")
    message: "Running minimap2 to prepare vrhyme"
    shell:
        """(date && samtools merge -@ {threads} {output.merged} {input} &&
        samtools sort -@ {threads} -o {output.sorted} {output.merged} && date) &> {log}"""

# Launch vrhyme using all prepared inputs
rule vrhyme:
    output: directory(os.path.join(RESULTS_DIR, "viruses", "vrhyme", "{type}_vrhyme", "vRhyme_best_bins_fasta")),
    input:
        viral_contigs = os.path.join(RESULTS_DIR, "viruses", "prep_vrhyme", "viruses_{type}_post_cobra.fna"),
        all_mapping = os.path.join(RESULTS_DIR, "viruses", "minimap2", "{type}_sorted_mapping_for_vrhyme.bam")
    conda: os.path.join(ENV_DIR, "vrhyme.yaml")
    threads: config['vrhyme']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "{type}_vrhyme.log")
    message: "Running vRhyme"
    shell:
        """(date && vRhyme -i {input.viral_contigs} -b {input.all_mapping} -t {threads} -o $(dirname {output}) && date) &> {log}"""

rule join_bins_vrhyme:
    output:
        joined = directory(os.path.join(RESULTS_DIR, "viruses", "vrhyme", "{type}_vrhyme", "vRhyme_joined_bins_fasta")),
        concat = os.path.join(RESULTS_DIR, "viruses", "vrhyme", "{type}_vrhyme", "{type}_vRhyme_joined_bins.fasta"),
    input: os.path.join(RESULTS_DIR, "viruses", "vrhyme", "{type}_vrhyme", "vRhyme_best_bins_fasta"),
    log: os.path.join(RESULTS_DIR, "logs", "{type}_vrhyme_joint.log")
    shell:
        """(date && python scripts/link_bin_sequences.py -i {input} -o {output.joined} &&
        cat {output.joined}/*.fasta > {output.concat} &&
        sed -i 's/>/>{wildcards.type}_/g' {output.concat} && date) &> {log}"""
