# Megahit rule
rule assembly_all:
    input: expand(os.path.join(RESULTS_DIR, "megahit", "{coassembly}_megahit", "{coassembly}.renamed.contigs.fa"), coassembly=SAMPLES)

def location(sample, read):
    return os.path.join(RESULTS_DIR, "cutadapt", sample+"_"+read+"_cutadapt.fastq.gz")

def coassembly(wildcards):
    return {
            "reads1": [location(wildcards.coassembly, "R1")],
            "reads2": [location(wildcards.coassembly, "R2")]
        }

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
    elif (wildcards.time == "T7") and (wildcards.type == "Coupon"):
        return {
            "reads1": [location(wildcards.time+"_S2_"+wildcards.type, "R1"), location(wildcards.time+"_S3_"+wildcards.type, "R1")],
            "reads2": [location(wildcards.time+"_S2_"+wildcards.type, "R2"), location(wildcards.time+"_S3_"+wildcards.type, "R2")]
        }
    return {
        "reads1": [location(wildcards.time+"_S1_"+wildcards.type, "R1"), location(wildcards.time+"_S2_"+wildcards.type, "R1"), location(wildcards.time+"_S3_"+wildcards.type, "R1")],
        "reads2": [location(wildcards.time+"_S1_"+wildcards.type, "R2"), location(wildcards.time+"_S2_"+wildcards.type, "R2"), location(wildcards.time+"_S3_"+wildcards.type, "R2")]
    }

rule megahit:
    output: os.path.join(RESULTS_DIR, "megahit", "{coassembly}_megahit", "{coassembly}.contigs.fa")
    input: unpack(coassembly)
    conda: os.path.join(ENV_DIR, "assembly.yaml")
    threads: config['megahit']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "{coassembly}_megahit.log")
    message: "Running MEGAHIT"
    shell:
        """(date && megahit --k-min 21 --k-max 255 --k-step 6 -t {threads} -f -o $(dirname {output}) --out-prefix {wildcards.coassembly} -1 $(echo {input.reads1} | sed 's/ /,/g') -2 $(echo {input.reads2} | sed 's/ /,/g') && date) &> {log}"""

rule rename_contigs:
    output: os.path.join(RESULTS_DIR, "megahit", "{coassembly}_megahit", "{coassembly}.renamed.contigs.fa")
    input: os.path.join(RESULTS_DIR, "megahit", "{coassembly}_megahit", "{coassembly}.contigs.fa")
    message: "Running renaming of MEGAHIT"
    shell:
        """sed -E 's/>k.*?_/>{wildcards.coassembly}_/g' {input} | sed -E 's/ flag=.*$//g' > {output}"""
