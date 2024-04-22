# Mapping reads on coassembly with minimap2 for COBRA
rule minimap2_for_cobra:
    output: os.path.join(RESULTS_DIR, "viruses", "minimap2", "{coassembly}_mapping_for_cobra.bam")
    input:
        assembly = os.path.join(RESULTS_DIR, "megahit", "{coassembly}_megahit", "{coassembly}.renamed.contigs.fa"),
        reads1 = os.path.join(RESULTS_DIR, "cutadapt", "{coassembly}_R1_cutadapt.fastq.gz"),
        reads2 = os.path.join(RESULTS_DIR, "cutadapt", "{coassembly}_R2_cutadapt.fastq.gz"),
    params:
        reference_bases_dealt_at_once = "16G"
    conda: os.path.join(ENV_DIR, "cobra.yaml")
    threads: config['minimap2']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "{coassembly}_mapping_for_cobra.log")
    message: "Running minimap2 to prepare COBRA"
    shell:
        """(date && minimap2 -ax sr -I {params.reference_bases_dealt_at_once} -t {threads} {input.assembly} {input.reads1} {input.reads2} | samtools view -@ {threads} -bS -o {output} && date) &> {log}"""

def coassembly_bam_files(wildcards):
    return [os.path.join(RESULTS_DIR, "viruses", "minimap2", wildcards.coassembly+"_mapping_for_cobra.bam")]

    if (wildcards.time == "T12") or (wildcards.type == "Water"):
        return [os.path.join(RESULTS_DIR, "viruses", "minimap2", wildcards.time+"_S1_"+wildcards.type+"_mapping_for_cobra.bam")]
    elif wildcards.time == "T0":
        return [os.path.join(RESULTS_DIR, "viruses", "minimap2", wildcards.time+"_S0_"+wildcards.type+"_mapping_for_cobra.bam")]
    elif (wildcards.time == "T7") and (wildcards.type == "Coupon"):
        return [os.path.join(RESULTS_DIR, "viruses", "minimap2", wildcards.time+"_S2_"+wildcards.type+"_mapping_for_cobra.bam"),
                os.path.join(RESULTS_DIR, "viruses", "minimap2", wildcards.time+"_S3_"+wildcards.type+"_mapping_for_cobra.bam")]
    return [os.path.join(RESULTS_DIR, "viruses", "minimap2", wildcards.time+"_S1_"+wildcards.type+"_mapping_for_cobra.bam"),
            os.path.join(RESULTS_DIR, "viruses", "minimap2", wildcards.time+"_S2_"+wildcards.type+"_mapping_for_cobra.bam"),
            os.path.join(RESULTS_DIR, "viruses", "minimap2", wildcards.time+"_S3_"+wildcards.type+"_mapping_for_cobra.bam")]

rule merge_mappings_for_cobra:
    output:
        merged = temp(os.path.join(RESULTS_DIR, "viruses", "minimap2", "{coassembly}_merged_mapping_for_cobra.bam")),
        sorted = os.path.join(RESULTS_DIR, "viruses", "minimap2", "{coassembly}_sorted_mapping_for_cobra.bam"),
    input: coassembly_bam_files
    params:
        reference_bases_dealt_at_once = "16G"
    conda: os.path.join(ENV_DIR, "cobra.yaml")
    threads: config['samtools']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "{coassembly}_merged_mapping_for_cobra.log")
    message: "Running minimap2 to prepare COBRA"
    shell:
        """(date && samtools merge -@ {threads} {output.merged} {input} &&
        samtools sort -@ {threads} -o {output.sorted} {output.merged} && date) &> {log}"""

# Calculate coverages from bam files for COBRA
rule metabat2_summarize:
    output: os.path.join(RESULTS_DIR, "viruses", "metabat2", "{coassembly}_contig_depths.txt")
    input: os.path.join(RESULTS_DIR, "viruses", "minimap2", "{coassembly}_sorted_mapping_for_cobra.bam")
    conda: os.path.join(ENV_DIR, "cobra.yaml")
    log: os.path.join(RESULTS_DIR, "logs", "{coassembly}_metabat2_summarize.log")
    message: "Running metabat2 to prepare COBRA"
    shell:
        """(date && jgi_summarize_bam_contig_depths --outputDepth {output} {input} && date) &> {log}"""

rule metabat2_conversion:
    output: os.path.join(RESULTS_DIR, "viruses", "metabat2", "{coassembly}_contig_depths_converted.txt")
    input: os.path.join(RESULTS_DIR, "viruses", "metabat2", "{coassembly}_contig_depths.txt")
    conda: os.path.join(ENV_DIR, "cobra.yaml")
    log: os.path.join(RESULTS_DIR, "logs", "{coassembly}_metabat2_conversion.log")
    message: "Converting metabat2 coverages to prepare COBRA"
    shell:
        """(date && python scripts/coverage.transfer.py -i {input} -o {output} && date) &> {log}"""

# Launch COBRA using all prepared inputs
rule cobra:
    output: os.path.join(RESULTS_DIR, "viruses", "cobra", "{coassembly}_cobra", "COBRA_joining_summary.txt"),
    input:
        all_contigs = os.path.join(RESULTS_DIR, "megahit", "{coassembly}_megahit", "{coassembly}.renamed.contigs.fa"),
        viral_contigs = os.path.join(RESULTS_DIR, "viruses", "prep_cobra", "viruses", "{coassembly}_for_COBRA.fna"),
        all_mapping = os.path.join(RESULTS_DIR, "viruses", "minimap2", "{coassembly}_sorted_mapping_for_cobra.bam"),
        all_coverage = os.path.join(RESULTS_DIR, "viruses", "metabat2", "{coassembly}_contig_depths_converted.txt"),
    conda: os.path.join(ENV_DIR, "cobra.yaml")
    threads: config['cobra']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "{coassembly}_cobra.log")
    message: "Running COBRA"
    shell:
        """(date && mkdir -p $(dirname $(dirname {output})) && rm -r $(dirname {output}) &&
        cobra-meta -t {threads} -f {input.all_contigs} -q {input.viral_contigs} -c {input.all_coverage} -m {input.all_mapping} -a megahit -mink 21 -maxk 255 -o $(dirname {output}) && date) &> {log}"""

# Statistics of viruses obtained post COBRA
rule statistics_cobra:
    output: os.path.join(RESULTS_DIR, "statistics", "statistics_COBRA.csv")
    input: expand(os.path.join(RESULTS_DIR, "viruses", "cobra", "{coassembly}_cobra", "COBRA_joining_summary.txt"), coassembly=SAMPLES_NO_CONTROLS),
    message: "Computing statistics post COBRA extension"
    shell:
        """
        echo "sample;#self_circular;#extended_circular;#extended_circular_unique;#extended_partial;#extended_partial_unique;#extended_failed;#orphan_end" > {output}
        for cobra_file in {input}; do
            cobra_dir=$(dirname $cobra_file);
            self_circular=$(grep -q -Po '(?<=# Category i   - Self_circular: )[0-9]+' $(echo $cobra_dir)/log && grep -Po '(?<=# Category i   - Self_circular: )[0-9]+' $(echo $cobra_dir)/log || echo 0);
            extended_circular=$(grep -q -Po '(?<=# Category ii  - Extended_circular: )[0-9]+' $(echo $cobra_dir)/log && grep -Po '(?<=# Category ii  - Extended_circular: )[0-9]+' $(echo $cobra_dir)/log || echo 0);
            extended_circular_unique=$(grep -q ">" $(echo $cobra_dir)/COBRA_category_ii-a_extended_circular_unique.fasta && grep ">" $(echo $cobra_dir)/COBRA_category_ii-a_extended_circular_unique.fasta | wc -l || echo 0);
            extended_partial=$(grep -q -Po '(?<=# Category ii  - Extended_partial: )[0-9]+' $(echo $cobra_dir)/log && grep -Po '(?<=# Category ii  - Extended_partial: )[0-9]+' $(echo $cobra_dir)/log || echo 0);
            extended_partial_unique=$(grep -q ">" $(echo $cobra_dir)/COBRA_category_ii-b_extended_partial_unique.fasta && grep ">" $(echo $cobra_dir)/COBRA_category_ii-b_extended_partial_unique.fasta | wc -l || echo 0);
            extended_failed=$(grep -q -Po '(?<=# Category ii  - Extended_failed \(due to COBRA rules\): )[0-9]+' $(echo $cobra_dir)/log && grep -Po '(?<=# Category ii  - Extended_failed \(due to COBRA rules\): )[0-9]+' $(echo $cobra_dir)/log || echo 0);
            orphan_end=$(grep -q -Po '(?<=# Category iii - Orphan end: )[0-9]+' $(echo $cobra_dir)/log && grep -Po '(?<=# Category iii - Orphan end: )[0-9]+' $(echo $cobra_dir)/log || echo 0);
            echo "$(basename $cobra_dir);$self_circular;$extended_circular;$extended_circular_unique;$extended_partial;$extended_partial_unique;$extended_failed;$orphan_end"
        done >> {output}
        """
