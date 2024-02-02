# Mapping reads on coassembly with bwa-mem2 (returns way more mappings than minimap2) for COBRA
def coassembly_with_result(wildcards):
    if (wildcards.time == "T12") or (wildcards.type == "Water"):
        return {
            "assembly": os.path.join(RESULTS_DIR, "final_set_virus", "HQ_viruses_dereplicated.fna"),
            "reads1": [location(wildcards.time+"_S1_"+wildcards.type, "R1")],
            "reads2": [location(wildcards.time+"_S1_"+wildcards.type, "R2")]
        }
    elif wildcards.time == "T0":
        return {
            "assembly": os.path.join(RESULTS_DIR, "final_set_virus", "HQ_viruses_dereplicated.fna"),
            "reads1": [location(wildcards.time+"_S0_"+wildcards.type, "R1")],
            "reads2": [location(wildcards.time+"_S0_"+wildcards.type, "R2")]
        }
    return {
        "assembly": os.path.join(RESULTS_DIR, "final_set_virus", "HQ_viruses_dereplicated.fna"),
        "reads1": [location(wildcards.time+"_S1_"+wildcards.type, "R1"), location(wildcards.time+"_S2_"+wildcards.type, "R1"), location(wildcards.time+"_S3_"+wildcards.type, "R1")],
        "reads2": [location(wildcards.time+"_S1_"+wildcards.type, "R2"), location(wildcards.time+"_S2_"+wildcards.type, "R2"), location(wildcards.time+"_S3_"+wildcards.type, "R2")]
    }

rule bwa_mem2_mapping:
    output: os.path.join(RESULTS_DIR, "bwa_mem2", "{time}_{type}_sorted_mapping_with_dereplicated_viruses.bam")
    input: unpack(coassembly_with_result),
    conda: os.path.join(ENV_DIR, "coverage_viruses.yaml")
    threads: config['bwamem2']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "{time}_{type}_bwa_mem2_mapping_with_dereplicated_viruses.log")
    message: "Running bwa-mem2 for final calculated of coverage"
    shell:
        """(date && bwa-mem2 index {input.assembly} &&
         bwa-mem2 mem -t {threads} {input.assembly} {input.reads1} {input.reads2} | samtools view -@ {threads} -bS | samtools sort -@ {threads} -o {output} - && date) &> {log}
         """

# Estimation of the covered fraction for each virus
rule bedtools_genomecov:
    output: os.path.join(RESULTS_DIR, "bedtools", "{coassembly}_coverage_lengths_dereplicated_viruses.txt")
    input: os.path.join(RESULTS_DIR, "bwa_mem2", "{coassembly}_sorted_mapping_with_dereplicated_viruses.bam")
    conda: os.path.join(ENV_DIR, "coverage_viruses.yaml")
    log: os.path.join(RESULTS_DIR, "logs", "{coassembly}_metabat2_summarize.log")
    message: "Running metabat2 to prepare COBRA"
    shell:
        """(date && bedtools genomecov -max 1 -ibam {input} > {output} && date) &> {log}"""
