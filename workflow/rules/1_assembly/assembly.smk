# Megahit rule
rule assembly_all:
    input: expand(os.path.join(RESULTS_DIR, "megahit", "{assembly}_megahit", "{assembly}.renamed.contigs.fa"), assembly=SAMPLES)

rule megahit:
    output: os.path.join(RESULTS_DIR, "megahit", "{assembly}_megahit", "{assembly}.contigs.fa")
    input: 
        reads1 = os.path.join(RESULTS_DIR, "cutadapt", "{assembly}_R1_cutadapt.fastq.gz"),
        reads2 = os.path.join(RESULTS_DIR, "cutadapt", "{assembly}_R2_cutadapt.fastq.gz")
    conda: os.path.join(ENV_DIR, "assembly.yaml")
    threads: config['megahit']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "{assembly}_megahit.log")
    message: "Running MEGAHIT"
    shell:
        """(date && megahit --presets meta-large -t {threads} -f -o $(dirname {output}) --out-prefix {wildcards.assembly} -1 {input.reads1} -2 {input.reads2} && date) &> {log}"""

rule contig2fastg:
    output: os.path.join(RESULTS_DIR, "megahit", "{assembly}_megahit", "{assembly}.contigs.fastg")
    input: os.path.join(RESULTS_DIR, "megahit", "{assembly}_megahit", "{assembly}.contigs.fa")
    conda: os.path.join(ENV_DIR, "assembly.yaml")
    threads: config['cutadapt']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "{assembly}_contig2fastg.log")
    message: "Running contig2fastg"
    shell:
        """(date && megahit_toolkit contig2fastg 127 {input} > {output} && date) &> {log}"""

rule fastg2gfa:
    output: os.path.join(RESULTS_DIR, "megahit", "{assembly}_megahit", "{assembly}.contigs.gfa")
    input: os.path.join(RESULTS_DIR, "megahit", "{assembly}_megahit", "{assembly}.contigs.fastg")
    conda: os.path.join(ENV_DIR, "assembly.yaml")
    threads: config['cutadapt']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "{assembly}_fastg2gfa.log")
    message: "Running fastg2gfa"
    shell:
        """(date && fastg2gfa {input} > {output} && date) &> {log}"""

rule gfa2fasta:
    output: os.path.join(RESULTS_DIR, "megahit", "{assembly}_megahit", "{assembly}.contigs.gfa.fasta")
    input: os.path.join(RESULTS_DIR, "megahit", "{assembly}_megahit", "{assembly}.contigs.gfa")
    conda: os.path.join(ENV_DIR, "assembly.yaml")
    threads: config['cutadapt']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "{assembly}_gfa2fasta.log")
    message: "Running gfa2fasta"
    shell:
        """(date && python scripts/gfa_to_fasta.py {input} {output} && date) &> {log}"""

rule rename_contigs:
    output: os.path.join(RESULTS_DIR, "megahit", "{assembly}_megahit", "{assembly}.renamed.contigs.fa")
    input: os.path.join(RESULTS_DIR, "megahit", "{assembly}_megahit", "{assembly}.contigs.gfa.fasta")
    message: "Running renaming of MEGAHIT"
    shell:
        """sed -E 's/>/>{wildcards.assembly}_/g' {input} > {output}"""

rule filter_length_1000:
    output: os.path.join(RESULTS_DIR, "megahit", "{assembly}_megahit", "{assembly}.filtered.renamed.contigs.fa")
    input: os.path.join(RESULTS_DIR, "megahit", "{assembly}_megahit", "{assembly}.renamed.contigs.fa")
    conda: os.path.join(ENV_DIR, "viral_detection.yaml")
    threads: config["filter_length"]["threads"]
    log: os.path.join(RESULTS_DIR, "logs/mapping/assembly_subsampled_{assembly}.log")
    message: "Remove contigs less than 1000 bp"
    shell:
        """(date && seqkit seq -j {threads} --remove-gaps -o {output} -m 1000 {input} && date) &> {log}"""

# get statistics about the assemblies
rule statistics_assembly:
    input:
        contigs = os.path.join(RESULTS_DIR, "megahit", "{assembly}_megahit", "{assembly}.renamed.contigs.fa"),
        r1 = lambda wildcards: SAMPLE_R1[wildcards.assembly]
    output: os.path.join(RESULTS_DIR, "megahit", "{assembly}_megahit", "{assembly}.assembly_stats.tsv")
    log: os.path.join(RESULTS_DIR, "logs/statistics/assembly_{assembly}.log")
    shell:
        """python scripts/assembly_stats.py --assembly {wildcards.assembly} --contigs {input.contigs} --r1 {input.r1} --output {output} &> {log}"""

rule statistics_assemblies_all:
    input: expand(os.path.join(RESULTS_DIR, "megahit", "{assembly}_megahit", "{assembly}.assembly_stats.tsv"), assembly=SAMPLES)
    output: os.path.join(RESULTS_DIR, "megahit", "all_assemblies_stats.tsv")
    shell:
        """awk 'FNR == 1 && NR != 1 {{next}} {{print}}' {input} > {output}"""
