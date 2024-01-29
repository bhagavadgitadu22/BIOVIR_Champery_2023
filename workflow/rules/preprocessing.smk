rule preprocessing:
    input:
        expand(os.path.join(RESULTS_DIR, "cutadapt", "{sample}.cutadapt.json"), sample=SAMPLES),
        expand(os.path.join(RESULTS_DIR, "multiqc_cutadapt/multiqc_report.html"))
    output:
        touch("preprocessing.done")


# Use cutadapt to remove adapters. Note that cutadapt works on the paired sequences
rule cutadapt:
    output:
        cut1 = os.path.join(RESULTS_DIR, "cutadapt", "{sample}_R1.cutadapt.fastq.gz"),
        cut2 = os.path.join(RESULTS_DIR, "cutadapt", "{sample}_R2.cutadapt.fastq.gz"),
        json = os.path.join(RESULTS_DIR, "cutadapt", "{sample}.cutadapt.json"),
    input:
        read1=os.path.join(READS_DIR, "{sample}_R1.fastq.gz"),
        read2=os.path.join(READS_DIR, "{sample}_R2.fastq.gz"),
    conda: os.path.join(ENV_DIR, "cutadapt.yaml")
    params:
        adapter_fwd = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA",
        adapter_rev = "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT",
    shell:
        """mkdir -p $(dirname {output.cut1});
        cutadapt -a {params.adapter_fwd} -A {params.adapter_rev} -o {output.cut1} -p {output.cut2} --json {output.json} {input.read1} {input.read2};
        """

rule cutadapt_cat:
    input:
        expand(os.path.join(RESULTS_DIR, "cutadapt", "{sample}.cutadapt.json"), sample=SAMPLES)
    output: temp(os.path.join(RESULTS_DIR, "cutadapt/cutadapt_cat.txt"))
    shell:
        "cat {input} > {output}"

        
# Combine all the samples. We still want to keep the read pairs separate
rule multiqc:
    output: os.path.join(RESULTS_DIR, "multiqc_cutadapt/multiqc_report.html")
    input: rules.cutadapt_cat.output
    conda: os.path.join(ENV_DIR, "multiqc.yaml")
    shell:
        """
        #smkdir -p os.path.join(RESULTS_DIR, "multiqc_cutadapt");
        multiqc $(dirname {input}) -o $(dirname {output});
        """

