# Mapping reads on coassembly with bwa-mem2 (returns way more mappings than minimap2) for COBRA
def coassembly_with_result(wildcards):
    if (wildcards.time == "T12") or (wildcards.type == "Water"):
        return {
            "assembly": os.path.join(RESULTS_DIR, "megahit", wildcards.time+"_"+wildcards.type+"_megahit", "final.contigs.fa"),
            "reads1": [location(wildcards.time+"_S1_"+wildcards.type, "R1")],
            "reads2": [location(wildcards.time+"_S1_"+wildcards.type, "R2")]
        }
    elif wildcards.time == "T0":
        return {
            "assembly": os.path.join(RESULTS_DIR, "megahit", wildcards.time+"_"+wildcards.type+"_megahit", "final.contigs.fa"),
            "reads1": [location(wildcards.time+"_S0_"+wildcards.type, "R1")],
            "reads2": [location(wildcards.time+"_S0_"+wildcards.type, "R2")]
        }
    return {
        "assembly": os.path.join(RESULTS_DIR, "megahit", wildcards.time+"_"+wildcards.type+"_megahit", "final.contigs.fa"),
        "reads1": [location(wildcards.time+"_S1_"+wildcards.type, "R1"), location(wildcards.time+"_S2_"+wildcards.type, "R1"), location(wildcards.time+"_S3_"+wildcards.type, "R1")],
        "reads2": [location(wildcards.time+"_S1_"+wildcards.type, "R2"), location(wildcards.time+"_S2_"+wildcards.type, "R2"), location(wildcards.time+"_S3_"+wildcards.type, "R2")]
    }

rule bwa_mem2_mapping:
    output: os.path.join(RESULTS_DIR, "bwa_mem2", "{time}_{type}_sorted_mapping.bam")
    input: unpack(coassembly_with_result),
    conda: os.path.join(ENV_DIR, "cobra.yaml")
    threads: config['bwamem2']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "{time}_{type}_bwa_mem2_mapping.log")
    message: "Running bwa-mem2 to prepare COBRA"
    shell:
        """(date && bwa-mem2 index {input.assembly} && 
         bwa-mem2 mem -t {threads} {input.assembly} {input.reads1} {input.reads2} | samtools view -@ {threads} -bS | samtools sort -@ {threads} -o {output} - && date) &> {log}
         """

# Calculate coverages from bam files for COBRA
rule metabat2_summarize:
    output: os.path.join(RESULTS_DIR, "metabat2", "{coassembly}_contig_depths.txt")
    input: os.path.join(RESULTS_DIR, "bwa_mem2", "{coassembly}_sorted_mapping.bam")
    conda: os.path.join(ENV_DIR, "cobra.yaml")
    log: os.path.join(RESULTS_DIR, "logs", "{coassembly}_metabat2_summarize.log")
    message: "Running metabat2 to prepare COBRA"
    shell:
        """(date && jgi_summarize_bam_contig_depths --outputDepth {output} {input} && date) &> {log}"""

rule metabat2_conversion:
    output: os.path.join(RESULTS_DIR, "metabat2", "{coassembly}_contig_depths_converted.txt")
    input: os.path.join(RESULTS_DIR, "metabat2", "{coassembly}_contig_depths.txt")
    conda: os.path.join(ENV_DIR, "cobra.yaml")
    log: os.path.join(RESULTS_DIR, "logs", "{coassembly}_metabat2_conversion.log")
    message: "Converting metabat2 coverages to prepare COBRA"
    shell:
        """(date && python coverage.transfer.py -i {input} -o {output} && date) &> {log}"""

# Launch COBRA using all prepared inputs
rule cobra:
    output: os.path.join(RESULTS_DIR, "cobra", "{coassembly}_cobra", "COBRA_joining_summary.txt")
    input:
        all_contigs = os.path.join(RESULTS_DIR, "megahit", "{coassembly}_megahit", "final.contigs.fa"),
        viral_contigs = os.path.join(RESULTS_DIR, "prep_cobra", "viruses", "{coassembly}_for_COBRA.fna"),
        all_mapping = os.path.join(RESULTS_DIR, "bwa_mem2", "{coassembly}_sorted_mapping.bam"),
        all_coverage = os.path.join(RESULTS_DIR, "metabat2", "{coassembly}_contig_depths_converted.txt"),
    conda: os.path.join(ENV_DIR, "cobra.yaml")
    threads: config['cobra']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "{coassembly}_cobra.log")
    message: "Running COBRA"
    shell:
        """
        cobra-meta -t {threads} -f {input.all_contigs} -q {input.viral_contigs} -c {input.all_coverage} -m {input.all_mapping} -a megahit -mink 21 -maxk 141 -o $(dirname {output})
        """

# Statistics of viruses obtained post COBRA
rule statistics_post_cobra:
    output: os.path.join(RESULTS_DIR, "statistics", "statistics_post_COBRA.csv")
    input: expand(os.path.join(RESULTS_DIR, "cobra", "{coassembly}_cobra", "COBRA_joining_summary.txt"), coassembly=COASSEMBLIES_NO_CONTROLS),
    message: "Computing statistics post COBRA extension"
    shell:
        """
        echo "sample;#self_circular;#extended_circular;#extended_circular_unique;#extended_partial;#extended_partial_unique;#extended_failed;#orphan_end" > {output}
        for cobra_file in {input}; do
            cobra_dir=$(dirname cobra_file);
            self_circular=$(grep -Po '(?<=# Category i   - Self_circular: )[0-9]+' ${cobra_dir}/log);
            extended_circular=$(grep -Po '(?<=# Category ii  - Extended_circular: )[0-9]+' ${cobra_dir}/log);
            extended_circular_unique=$(grep ">" ${cobra_dir}/COBRA_category_ii-a_extended_circular_unique.fasta | wc -l);
            extended_partial=$(grep -Po '(?<=# Category ii  - Extended_partial: )[0-9]+' ${cobra_dir}/log);
            extended_partial_unique=$(grep ">" ${cobra_dir}/COBRA_category_ii-b_extended_partial_unique.fasta | wc -l);
            extended_failed=$(grep -Po '(?<=# Category ii  - Extended_failed \(due to COBRA rules\): )[0-9]+' ${cobra_dir}/log);
            orphan_end=$(grep -Po '(?<=# Category iii - Orphan end: )[0-9]+' ${cobra_dir}/log);
            echo "$(basename cobra_dir);$self_circular;$extended_circular;$extended_circular_unique;$extended_partial;$extended_partial_unique;$extended_failed;$orphan_end"
        done >> {output}
        """
