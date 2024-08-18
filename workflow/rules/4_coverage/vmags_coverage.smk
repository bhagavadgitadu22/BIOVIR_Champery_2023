# Mapping all reads on final viral dataset with minimap2 for calculations of coverages
rule minimap2_for_coverage_vmags:
    output: os.path.join(RESULTS_DIR, "viruses", "minimap2", "{assembly}_mapping_on_{completeness}_viruses_for_coverage.bam")
    input:
        assembly = os.path.join(RESULTS_DIR, "viruses", "final_set_virus", "{completeness}_viruses_dereplicated.fna"),
        reads1 = os.path.join(RESULTS_DIR, "cutadapt", "{assembly}_R1_cutadapt.fastq.gz"),
        reads2 = os.path.join(RESULTS_DIR, "cutadapt", "{assembly}_R2_cutadapt.fastq.gz"),
    params:
        reference_bases_dealt_at_once = "16G"
    conda: os.path.join(ENV_DIR, "coverage.yaml")
    threads: config['minimap2']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "{assembly}_mapping_on_{completeness}_viruses_for_coverage.log")
    message: "Running minimap2 to calculate coverage"
    shell:
        """(date && minimap2 -ax sr -I {params.reference_bases_dealt_at_once} -t {threads} {input.assembly} {input.reads1} {input.reads2} | samtools view -@ {threads} -bS -o {output} && date) &> {log}"""

rule sort_mappings_for_coverage_vmags:
    output: os.path.join(RESULTS_DIR, "viruses", "minimap2", "{assembly}_sorted_mapping_on_{completeness}_viruses_for_coverage.bam")
    input: rules.minimap2_for_coverage_vmags.output
    conda: os.path.join(ENV_DIR, "coverage.yaml")
    threads: config['samtools']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "{assembly}_sorted_mapping_{completeness}_viruses_for_coverage.log")
    message: "Sort mappings minimap2 for calculation of coverages"
    shell:
        """(date && samtools sort -@ {threads} -o {output} {input} && date) &> {log}"""

rule filter_mappings_for_coverage_vmags:
    output: os.path.join(RESULTS_DIR, "viruses", "minimap2", "{assembly}_filtered_mapping_on_{completeness}_viruses_for_coverage.bam")
    input: rules.sort_mappings_for_coverage_vmags.output
    params:
        min_read_identity=95,
        min_read_coverage=75
    log: os.path.join(RESULTS_DIR, "logs/{assembly}_filtered_mapping_{completeness}_viruses_for_coverage_vmags.log")
    conda: os.path.join(ENV_DIR, "coverage.yaml")
    threads: config['coverm']['threads']
    message: "Filtering the mapping of the vmags for all the samples"
    shell:
        "(date && coverm filter -t {threads} -b {input} --min-read-percent-identity {params.min_read_identity} --min-read-aligned-percent {params.min_read_coverage} -o {output} && date) &> {log}"

# Estimation of the covered fraction for each virus
rule bedtools_genomecov_vmags:
    output: os.path.join(RESULTS_DIR, "viruses", "bedtools", "{assembly}_coverage_lengths_on_{completeness}_viruses.txt")
    input: rules.filter_mappings_for_coverage_vmags.output
    conda: os.path.join(ENV_DIR, "coverage.yaml")
    threads: config['bedtools']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "{assembly}_genomecov_{completeness}_viruses.log")
    message: "Running bedtools genomecov"
    shell:
        """(date && bedtools genomecov -max 1 -ibam {input} | awk '$2=="1"' | awk '$1!="genome"' | sed 's/^/{wildcards.assembly}\t/g' > {output} && date) &> {log}"""

rule coverm_contig_vmags:
    output: os.path.join(RESULTS_DIR, "viruses", "coverm", "coverm_{completeness}_viruses_coverages.tsv")
    input: expand(os.path.join(RESULTS_DIR, "viruses", "minimap2", "{sample}_filtered_mapping_on_{{completeness}}_viruses_for_coverage.bam"), sample=SAMPLES)
    params:
        calculation_method="trimmed_mean",
    conda: os.path.join(ENV_DIR, "coverage.yaml")
    threads: config['coverm']['threads']
    log: os.path.join(RESULTS_DIR, "logs/coverm_{completeness}_viruses.log")
    message: "Getting coverage of the viruses for all the samples"
    shell:
        "(date && coverm contig -t {threads} -b {input} -m {params.calculation_method} -o {output} && date) &> {log}"

rule final_coverage_viruses:
    output:
        filename=os.path.join(RESULTS_DIR, "viruses", "coverm", "coverm_{completeness}_viruses_coverages_filtered.tsv")
    input: 
        coverage=os.path.join(RESULTS_DIR, "viruses", "coverm", "coverm_{completeness}_viruses_coverages.tsv"),
        presence=expand(os.path.join(RESULTS_DIR, "viruses", "bedtools", "{sample}_coverage_lengths_on_{{completeness}}_viruses.txt"), sample=SAMPLES),
    threads: config['minimap2']['threads']
    log: os.path.join(RESULTS_DIR, "logs/coverm_filter_{completeness}_viruses.log")
    shell: 
        """(date && python scripts/discarding_absent_vmags_from_coverages.py {input.coverage} $(echo {input.presence} | cut -d " " -f1) {wildcards.completeness} {output.filename} && date) &> {log}"""
