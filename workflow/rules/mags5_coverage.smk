# Concatenating MAGs
rule merge_contigs_mags:
    output: directory(os.path.join(RESULTS_DIR, "bins/finalMergedBins"))
    input: os.path.join(RESULTS_DIR, "bins/finalBins")
    log: os.path.join(RESULTS_DIR, "logs/merge_contigs_mags.log")
    shell:
        """(date && mkdir -p {output} &&
        for f in $(ls {input}); do python scripts/merging_contigs.py {input}/$f {output}/$(basename $f); done && 
        date) &> {log}"""

rule concatenate_mags:
    output: os.path.join(RESULTS_DIR, "bins/concat_mags.fa")
    input: os.path.join(RESULTS_DIR, "bins/finalMergedBins")
    message: "Concatenating all dereplicated MAGS"
    shell:
        """for f in {input}/*.fa; do (cat $f; echo); done > {output}"""

# Mapping reads to MAGs
rule minimap2_for_coverage_mags:
    output: os.path.join(RESULTS_DIR, "bins", "minimap2", "{sample}_mapping_for_coverage_mags.bam")
    input:
        assembly = rules.concatenate_mags.output,
        reads1 = os.path.join(RESULTS_DIR, "cutadapt", "{sample}_R1_cutadapt.fastq.gz"),
        reads2 = os.path.join(RESULTS_DIR, "cutadapt", "{sample}_R2_cutadapt.fastq.gz"),
    params:
        reference_bases_dealt_at_once = "16G"
    conda: os.path.join(ENV_DIR, "coverage_viruses.yaml")
    threads: config['minimap2']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "{sample}_mapping_for_coverage_mags.log")
    message: "Running minimap2 to calculate coverage of MAGs"
    shell:
        """(date && minimap2 -ax sr --split-prefix temp_{wildcards.sample} -I {params.reference_bases_dealt_at_once} -t {threads} {input.assembly} {input.reads1} {input.reads2} | samtools view -@ {threads} -bS -o {output} && date) &> {log}"""

rule sort_mappings_for_coverages_mags:
    output: os.path.join(RESULTS_DIR, "bins", "minimap2", "{sample}_sorted_mapping_for_coverage_mags.bam")
    input: os.path.join(RESULTS_DIR, "bins", "minimap2", "{sample}_mapping_for_coverage_mags.bam")
    conda: os.path.join(ENV_DIR, "coverage_viruses.yaml")
    threads: config['samtools']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "{sample}_sorted_mapping_for_coverage_mags.log")
    message: "Sort mappings minimap2 for calculation of coverages of MAGs"
    shell:
        """(date && samtools sort -@ {threads} -o {output} {input} && date) &> {log}"""

# Estimation of the covered fraction for each virus
rule bedtools_genomecov_mags:
    output: os.path.join(RESULTS_DIR, "bins", "bedtools", "{sample}_coverage_lengths_mags.txt")
    input: os.path.join(RESULTS_DIR, "bins", "minimap2", "{sample}_sorted_mapping_for_coverage_mags.bam"),
    conda: os.path.join(ENV_DIR, "coverage_viruses.yaml")
    log: os.path.join(RESULTS_DIR, "logs", "{sample}_genomecov_viruses.log")
    message: "Running bedtools genomecov"
    shell:
        """(date && bedtools genomecov -max 1 -ibam {input} | awk '$2=="1"' | awk '$1!="genome"' | sed 's/^/{wildcards.sample}\t/g' > {output} && date) &> {log}"""

rule coverm_contig_mags:
    output: os.path.join(RESULTS_DIR, "bins", "coverm/coverm_mags_coverages.tsv")
    input: expand(os.path.join(RESULTS_DIR, "bins", "minimap2", "{sample}_sorted_mapping_for_coverage_mags.bam"), sample=SAMPLES)
    params:
        min_read_identity=95,
        min_read_coverage=75,
        calculation_method="trimmed_mean",
    log: os.path.join(RESULTS_DIR, "logs/coverm_mags.log")
    conda: os.path.join(ENV_DIR, "coverage_viruses.yaml")
    threads: config['coverm']['threads']
    message: "Getting coverage of the mags for all the samples"
    shell:
        "(date && coverm contig -t {threads} -b {input} --min-read-percent-identity {params.min_read_identity} --min-read-aligned-percent {params.min_read_coverage} -m {params.calculation_method} -o {output} && date) &> {log}"

rule final_coverage_mags:
    output:
        filename=os.path.join(RESULTS_DIR, "bins", "coverm/coverm_mags_coverages_filtered.tsv")
    input:
        coverage=os.path.join(RESULTS_DIR, "bins", "coverm/coverm_mags_coverages.tsv"),
        presence=expand(os.path.join(RESULTS_DIR, "bins", "bedtools", "{sample}_coverage_lengths_mags.txt"), sample=SAMPLES),
    threads: config['minimap2']['threads']
    log: os.path.join(RESULTS_DIR, "logs/coverm_filter_mags.log")
    shell:
        """(date && python scripts/discarding_absent_mags_from_coverages.py {input.coverage} $(echo {input.presence} | cut -d " " -f1) {output.filename} && date) &> {log}"""
