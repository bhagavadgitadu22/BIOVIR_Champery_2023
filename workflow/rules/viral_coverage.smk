# Mapping reads on coassembly with minimap2 for calcations of coverages
rule minimap2_for_coverage:
    output: os.path.join(RESULTS_DIR, "minimap2", "{time}_{site}_{type}_mapping_for_coverage.bam")
    input:
        assembly = os.path.join(RESULTS_DIR, "final_set_virus", "HQ_viruses_dereplicated.fna"),
        reads1 = os.path.join(RESULTS_DIR, "cutadapt", "{time}_{site}_{type}_R1_cutadapt.fastq.gz"),
        reads2 = os.path.join(RESULTS_DIR, "cutadapt", "{time}_{site}_{type}_R2_cutadapt.fastq.gz"),
    params:
        reference_bases_dealt_at_once = "16G"
    conda: os.path.join(ENV_DIR, "coverage_viruses.yaml")
    threads: config['minimap2']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "{time}_{site}_{type}_mapping_for_coverage.log")
    message: "Running minimap2 to calculate coverage"
    shell:
        """(date && minimap2 -ax sr -I {params.reference_bases_dealt_at_once} -t {threads} {input.assembly} {input.reads1} {input.reads2} | samtools view -@ {threads} -bS -o {output} && date) &> {log}"""

def coassembly_bam_files(wildcards):
    if (wildcards.time == "T12") or (wildcards.type == "Water"):
        return [os.path.join(RESULTS_DIR, "minimap2", wildcards.time+"_S1_"+wildcards.type+"_mapping_for_coverage.bam")]
    elif wildcards.time == "T0":
        return [os.path.join(RESULTS_DIR, "minimap2", wildcards.time+"_S0_"+wildcards.type+"_mapping_for_coverage.bam")]
    return [os.path.join(RESULTS_DIR, "minimap2", wildcards.time+"_S1_"+wildcards.type+"_mapping_for_coverage.bam"),
            os.path.join(RESULTS_DIR, "minimap2", wildcards.time+"_S2_"+wildcards.type+"_mapping_for_coverage.bam"),
            os.path.join(RESULTS_DIR, "minimap2", wildcards.time+"_S3_"+wildcards.type+"_mapping_for_coverage.bam")]

rule merge_mappings_for_coverages:
    output:
        merged = temp(os.path.join(RESULTS_DIR, "minimap2", "{time}_{type}_merged_mapping_for_coverage.bam")),
        sorted = os.path.join(RESULTS_DIR, "minimap2", "{time}_{type}_sorted_mapping_for_coverage.bam"),
    input: coassembly_bam_files
    params:
        reference_bases_dealt_at_once = "16G"
    conda: os.path.join(ENV_DIR, "coverage_viruses.yaml")
    threads: config['samtools']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "{time}_{type}_merged_mapping_for_coverage.log")
    message: "Merging mappings minimap2 for calculation of coverages"
    shell:
        """(date && samtools merge -@ {threads} {output.merged} {input} &&
        samtools sort -@ {threads} -o {output.sorted} {output.merged} && date) &> {log}"""

# Estimation of the covered fraction for each virus
rule bedtools_genomecov:
    output: os.path.join(RESULTS_DIR, "bedtools", "{coassembly}_coverage_lengths_dereplicated_viruses.txt")
    input: os.path.join(RESULTS_DIR, "minimap2", "{coassembly}_sorted_mapping_for_coverage.bam"),
    conda: os.path.join(ENV_DIR, "coverage_viruses.yaml")
    log: os.path.join(RESULTS_DIR, "logs", "{coassembly}_genomecov_viruses.log")
    message: "Running bedtools genomecov"
    shell:
        """(date && bedtools genomecov -max 1 -ibam {input} | awk '$2=="1"' | awk '$1!="genome"' | sed 's/^/{wildcards.coassembly}\t/g' > {output} && date) &> {log}"""
