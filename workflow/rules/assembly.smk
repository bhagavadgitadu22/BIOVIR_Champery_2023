# Megahit rule
rule assembly_all:
    input: expand(os.path.join(RESULTS_DIR, "megahit", "{coassembly}_megahit", "final.contigs.fa"), coassembly=COASSEMBLIES)

def location(sample, read):
    return os.path.join(RESULTS_DIR, "cutadapt", sample+"_"+read+"_cutadapt.fastq.gz")

def coassembly(wildcards):
    if (wildcards.time == "T12") or (wildcards.type == "Water"):
        return {
            "reads1": [location(wildcards.time+"_S1_"+wildcards.type, "R1")],
            "reads2": [location(wildcards.time+"_S1_"+wildcards.type, "R2")]
        }
    elif wildcards.time == "T0":
        return {
            "reads1": [location(wildcards.time+"_S0_"+wildcards.type, "R1")],
            "reads2": [location(wildcards.time+"_S0_"+wildcards.type, "R2")]
        }
    return {
        "reads1": [location(wildcards.time+"_S1_"+wildcards.type, "R1"), location(wildcards.time+"_S2_"+wildcards.type, "R1"), location(wildcards.time+"_S3_"+wildcards.type, "R1")],
        "reads2": [location(wildcards.time+"_S1_"+wildcards.type, "R2"), location(wildcards.time+"_S2_"+wildcards.type, "R2"), location(wildcards.time+"_S3_"+wildcards.type, "R2")]
    }

rule megahit:
    output: os.path.join(RESULTS_DIR, "megahit", "{time}_{type}_megahit", "final.contigs.fa")
    input: unpack(coassembly)
    conda: os.path.join(ENV_DIR, "assembly.yaml")
    log: os.path.join(RESULTS_DIR, "logs", "{time}_{type}_megahit.log")
    message: "Running MEGAHIT"
    shell:
        """(date && megahit -f -o $(dirname {output}) -1 $(echo {input.reads1} | sed 's/ /,/g') -2 $(echo {input.reads2} | sed 's/ /,/g') && date) &> {log}"""
