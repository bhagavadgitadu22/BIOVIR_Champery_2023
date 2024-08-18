# Mapping reads to MAGs
rule minimap2_for_coverage_mags:
    output: os.path.join(RESULTS_DIR, "bins", "minimap2", "{sample}_mapping_for_coverage_mags.bam")
    input:
        assembly = rules.concatenate_mags.output,
        reads1 = os.path.join(RESULTS_DIR, "cutadapt", "{sample}_R1_cutadapt.fastq.gz"),
        reads2 = os.path.join(RESULTS_DIR, "cutadapt", "{sample}_R2_cutadapt.fastq.gz"),
    params:
        reference_bases_dealt_at_once = "16G"
    conda: os.path.join(ENV_DIR, "coverage.yaml")
    threads: config['minimap2']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "{sample}_mapping_for_coverage_mags.log")
    message: "Running minimap2 to calculate coverage of MAGs"
    shell:
        """(date && minimap2 -ax sr --split-prefix temp_{wildcards.sample} -I {params.reference_bases_dealt_at_once} -t {threads} {input.assembly} {input.reads1} {input.reads2} | samtools view -@ {threads} -bS -o {output} && date) &> {log}"""

rule sort_mappings_for_coverage_mags:
    output: os.path.join(RESULTS_DIR, "bins", "minimap2", "{sample}_sorted_mapping_for_coverage_mags.bam")
    input: os.path.join(RESULTS_DIR, "bins", "minimap2", "{sample}_mapping_for_coverage_mags.bam")
    conda: os.path.join(ENV_DIR, "coverage.yaml")
    threads: config['samtools']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "{sample}_sorted_mapping_for_coverage_mags.log")
    message: "Sort mappings minimap2 for calculation of coverages of MAGs"
    shell:
        """(date && samtools sort -@ {threads} -o {output} {input} && date) &> {log}"""

rule filter_mappings_for_coverage_mags:
    output: os.path.join(RESULTS_DIR, "bins", "minimap2", "{sample}_filtered_mapping_for_coverage_mags.bam")
    input: os.path.join(RESULTS_DIR, "bins", "minimap2", "{sample}_sorted_mapping_for_coverage_mags.bam")
    params:
        min_read_identity=95,
        min_read_coverage=75
    log: os.path.join(RESULTS_DIR, "logs/{sample}_filtered_mapping_for_coverage_mags.log")
    conda: os.path.join(ENV_DIR, "coverage.yaml")
    threads: config['coverm']['threads']
    message: "Filtering the mapping of the mags for all the samples"
    shell:
        "(date && coverm filter -t {threads} -b {input} --min-read-percent-identity {params.min_read_identity} --min-read-aligned-percent {params.min_read_coverage} -o {output} && date) &> {log}"

# Estimation of the covered fraction for each virus
rule bedtools_genomecov_mags:
    output: os.path.join(RESULTS_DIR, "bins", "bedtools", "{sample}_coverage_lengths_mags.txt")
    input: os.path.join(RESULTS_DIR, "bins", "minimap2", "{sample}_filtered_mapping_for_coverage_mags.bam"),
    conda: os.path.join(ENV_DIR, "coverage.yaml")
    threads: config['bedtools']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "{sample}_genomecov_viruses.log")
    message: "Running bedtools genomecov"
    shell:
        """(date && bedtools genomecov -max 1 -ibam {input} | awk '$2=="1"' | awk '$1!="genome"' | sed 's/^/{wildcards.sample}\t/g' > {output} && date) &> {log}"""

rule coverm_contig_mags:
    output: os.path.join(RESULTS_DIR, "bins", "coverm/coverm_mags_coverages.tsv")
    input: expand(os.path.join(RESULTS_DIR, "bins", "minimap2", "{sample}_filtered_mapping_for_coverage_mags.bam"), sample=SAMPLES)
    params:
        calculation_method="trimmed_mean"
    log: os.path.join(RESULTS_DIR, "logs/coverm_mags.log")
    conda: os.path.join(ENV_DIR, "coverage.yaml")
    threads: config['coverm']['threads']
    message: "Getting coverage of the mags for all the samples"
    shell:
        "(date && coverm contig -t {threads} -b {input} -m {params.calculation_method} -o {output} && date) &> {log}"

rule final_coverage_mags:
    output: os.path.join(RESULTS_DIR, "bins", "coverm/coverm_mags_coverages_filtered.tsv")
    input:
        coverage=os.path.join(RESULTS_DIR, "bins", "coverm/coverm_mags_coverages.tsv"),
        presence=expand(os.path.join(RESULTS_DIR, "bins", "bedtools", "{sample}_coverage_lengths_mags.txt"), sample=SAMPLES),
    threads: config['minimap2']['threads']
    log: os.path.join(RESULTS_DIR, "logs/coverm_filter_mags.log")
    shell:
        """(date && python scripts/discarding_absent_mags_from_coverages.py {input.coverage} $(echo {input.presence} | cut -d " " -f1) {output} && date) &> {log}"""
