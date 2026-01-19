# Mapping reads to MAGs
def choose_input_file(wildcards):
    if wildcards.kingdom == "bins":
        return rules.concatenate_mags.output
    elif wildcards.kingdom == "viruses":
        if wildcards.completeness == "HQ":
            return os.path.join(RESULTS_DIR, "viruses", "final_set_virus", "HQ_viruses_dereplicated.fna")
        elif wildcards.completeness == "all":
            return os.path.join(RESULTS_DIR, "viruses", "final_set_virus", "all_viruses_dereplicated.fna")

rule minimap2_for_coverage:
    output: os.path.join(RESULTS_DIR, "{kingdom}", "minimap2", "{sample}_mapping_for_coverage_{completeness}_{kingdom}.bam")
    input:
        assembly = choose_input_file,
        reads1 = os.path.join(RESULTS_DIR, "cutadapt", "{sample}_R1_cutadapt.fastq.gz"),
        reads2 = os.path.join(RESULTS_DIR, "cutadapt", "{sample}_R2_cutadapt.fastq.gz"),
    params:
        reference_bases_dealt_at_once = "16G"
    conda: os.path.join(ENV_DIR, "coverage.yaml")
    threads: config['minimap2']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "{sample}_mapping_for_coverage_{completeness}_{kingdom}.log")
    message: "Running minimap2 to calculate coverage"
    shell:
        """(date && minimap2 -ax sr --split-prefix $(dirname {output})/temp_{wildcards.sample}_{wildcards.completeness} -I {params.reference_bases_dealt_at_once} -t {threads} {input.assembly} {input.reads1} {input.reads2} | samtools view -@ {threads} -bS -o {output} && date) &> {log}"""

rule sort_mappings_for_coverage:
    output: os.path.join(RESULTS_DIR, "{kingdom}", "minimap2", "{sample}_sorted_mapping_for_coverage_{completeness}_{kingdom}.bam")
    input: os.path.join(RESULTS_DIR, "{kingdom}", "minimap2", "{sample}_mapping_for_coverage_{completeness}_{kingdom}.bam")
    conda: os.path.join(ENV_DIR, "coverage.yaml")
    threads: config['samtools']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "{sample}_sorted_mapping_for_coverage_{completeness}_{kingdom}.log")
    message: "Sort mappings minimap2 for calculation of coverages"
    shell:
        """(date && samtools view -@ {threads} -b -F 4 {input} | samtools sort -@ {threads} -o {output} && date) &> {log}"""

rule filter_mappings_for_coverage:
    output: os.path.join(RESULTS_DIR, "{kingdom}", "minimap2", "{sample}_filtered_mapping_for_coverage_{completeness}_{kingdom}.bam")
    input: os.path.join(RESULTS_DIR, "{kingdom}", "minimap2", "{sample}_sorted_mapping_for_coverage_{completeness}_{kingdom}.bam")
    params:
        min_read_identity=95,
        min_read_coverage=75
    conda: os.path.join(ENV_DIR, "coverage.yaml")
    threads: config['coverm']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "{sample}_filtered_mapping_for_coverage_{completeness}_{kingdom}.log")
    message: "Filtering the mappings for all the samples"
    shell:
        "(date && coverm filter -t {threads} -b {input} --min-read-percent-identity {params.min_read_identity} --min-read-aligned-percent {params.min_read_coverage} -o {output} && date) &> {log}"

rule index_mappings_for_coverage:
    output: os.path.join(RESULTS_DIR, "{kingdom}", "minimap2", "{sample}_filtered_mapping_for_coverage_{completeness}_{kingdom}.bam.bai")
    input: os.path.join(RESULTS_DIR, "{kingdom}", "minimap2", "{sample}_filtered_mapping_for_coverage_{completeness}_{kingdom}.bam")
    conda: os.path.join(ENV_DIR, "coverage.yaml")
    threads: config['samtools']['threads']
    log: os.path.join(RESULTS_DIR, "logs/{sample}_index_filtered_mapping_for_coverage_{completeness}_{kingdom}.log")
    message: "Indexing the mappings for all the samples"
    shell:
        "(date && samtools index -@ {threads} {input} && date) &> {log}"

# Estimation of the covered fraction for each virus
rule metapresence_from_mappings_for_coverage:
    output: os.path.join(RESULTS_DIR, "{kingdom}", "metapresence", "metapresence_for_{sample}_from_{completeness}_{kingdom}_abundances.tsv")
    input: 
        genomes = choose_input_file,
        mapping = os.path.join(RESULTS_DIR, "{kingdom}", "minimap2", "{sample}_filtered_mapping_for_coverage_{completeness}_{kingdom}.bam"),
        index = os.path.join(RESULTS_DIR, "{kingdom}", "minimap2", "{sample}_filtered_mapping_for_coverage_{completeness}_{kingdom}.bam.bai")
    conda: os.path.join(ENV_DIR, "metapresence.yaml")
    threads: config['samtools']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "{sample}_metapresence_for_coverage_{completeness}_{kingdom}.log")
    message: "Metapresence to remove false-positive presence from coverages"
    shell:
        "(date && python scripts/metapresence_downloaded_18_August_2024.py {input.genomes} {input.mapping} --all_contigs -p {threads} -o $(echo {output} | sed 's/_abundances.tsv//') && date) &> {log}"

rule coverm_contig:
    output: os.path.join(RESULTS_DIR, "{kingdom}", "coverm", "coverm_{method}_for_{completeness}_{kingdom}.tsv")
    input: expand(os.path.join(RESULTS_DIR, "{{kingdom}}", "minimap2", "{sample}_filtered_mapping_for_coverage_{{completeness}}_{{kingdom}}.bam"), sample=SAMPLES)
    conda: os.path.join(ENV_DIR, "coverage.yaml")
    threads: config['coverm']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "coverm_{method}_for_{completeness}_{kingdom}.log")
    message: "Getting coverage of the mags for all the samples"
    shell:
        "(date && coverm contig -t {threads} -b {input} -m {wildcards.method} -o {output} && date) &> {log}"

rule final_coverage:
    output: os.path.join(RESULTS_DIR, "{kingdom}", "coverm", "filtered_coverm_{method}_for_{completeness}_{kingdom}.tsv")
    input:
        coverage=os.path.join(RESULTS_DIR, "{kingdom}", "coverm", "coverm_{method}_for_{completeness}_{kingdom}.tsv"),
        presence=expand(os.path.join(RESULTS_DIR, "{{kingdom}}", "metapresence", "metapresence_for_{sample}_from_{{completeness}}_{{kingdom}}_abundances.tsv"), sample=SAMPLES),
    threads: config['minimap2']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "coverm_{method}_filter_for_{completeness}_{kingdom}.log")
    shell:
        """(date && python scripts/discarding_absent_species_from_coverages.py {input.coverage} $(echo {input.presence} | cut -d " " -f1) {wildcards.completeness} {wildcards.kingdom} {output} && date) &> {log}"""
