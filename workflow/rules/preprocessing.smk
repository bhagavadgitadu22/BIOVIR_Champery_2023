# Use cutadapt to remove adapters. Note that cutadapt works on the paired sequences
rule cutadapt:
    output:
        cut1 = os.path.join(RESULTS_DIR, "cutadapt", "{sample}_R1_cutadapt.fastq.gz"),
        cut2 = os.path.join(RESULTS_DIR, "cutadapt", "{sample}_R2_cutadapt.fastq.gz"),
        json = os.path.join(RESULTS_DIR, "cutadapt", "{sample}_cutadapt.json"),
    input:
        read1 = os.path.join(READS_DIR, "{sample}_R1.fastq.gz"),
        read2 = os.path.join(READS_DIR, "{sample}_R2.fastq.gz"),
    conda: os.path.join(ENV_DIR, "preprocessing.yaml")
    log: os.path.join(RESULTS_DIR, "cutadapt", "{sample}_cutadapt.log")
    params:
        adapter_fwd = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA",
        adapter_rev = "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT",
    shell:
        """cutadapt -a {params.adapter_fwd} -A {params.adapter_rev} --json {output.json} -o {output.cut1} -p {output.cut2} {input.read1} {input.read2} &> {log}"""

# FastQC
rule fastqc:
    output: os.path.join(RESULTS_DIR, "fastqc", "{sample}_{read}_cutadapt_fastqc.html")
    input: os.path.join(RESULTS_DIR, "cutadapt", "{sample}_{read}_cutadapt.fastq.gz")
    conda: os.path.join(ENV_DIR, "preprocessing.yaml")
    log: os.path.join(RESULTS_DIR, "fastqc", "{sample}_{read}_cutadapt_fastqc.log")
    shell:
        """fastqc -o $(dirname {output}) {input} &> {log}"""
        
# Combine all the samples. We still want to keep the read pairs separate
rule multiqc:
    output: os.path.join(RESULTS_DIR, "multiqc_preprocessing/multiqc_report.html")
    input: expand(os.path.join(RESULTS_DIR, "fastqc", "{sample}_{read}_cutadapt_fastqc.html"), sample=SAMPLES, read=["R1", "R2"])
    conda: os.path.join(ENV_DIR, "preprocessing.yaml")
    log: os.path.join(RESULTS_DIR, "multiqc_preprocessing/multiqc_preprocessing.log")
    params: RESULTS_DIR
    shell:
        """multiqc {params}/cutadapt {params}/fastqc -o $(dirname {output}) &> {log}"""
