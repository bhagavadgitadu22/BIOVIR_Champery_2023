rule mags_generation:
    input:
        expand(os.path.join(RESULTS_DIR, "bins/{coassembly}/metabat2"), coassembly = COASSEMBLIES_NO_CONTROLS),
        expand(os.path.join(RESULTS_DIR, "bins/{coassembly}/concoct/concoct_clustering_merged.csv"), coassembly = COASSEMBLIES_NO_CONTROLS),
        expand(os.path.join(RESULTS_DIR, "bins/{coassembly}/metabinner/metabinner_result.tsv"), coassembly = COASSEMBLIES_NO_CONTROLS)

# First binning tool: metabat2
rule metabat2_mapping:
    output:
        os.path.join(RESULTS_DIR, "bins/{coassembly}/{coassembly}_metabat_cov.txt")
    input:
        expand(os.path.join(RESULTS_DIR, "bins", "minimap2", "pairs_merged", "{{coassembly}}_vs_{coassembly_2}_sorted_mapping.bam"), coassembly_2=COASSEMBLIES_NO_CONTROLS_2)
    conda:
        os.path.join(ENV_DIR, "binning_meta.yaml")
    threads:
        config["metabat2"]["threads"]
    log:
        out=os.path.join(RESULTS_DIR, "logs/metabat_mapping/{coassembly}.out.log"),
        err=os.path.join(RESULTS_DIR, "logs/metabat_mapping/{coassembly}.err.log")
    message:
        "Running the first part of metabat2 to estimate the coverage"
    shell:
        "(date && jgi_summarize_bam_contig_depths --outputDepth {output} {input} && date) 2> {log.err} > {log.out}"

rule metabat2:
    output:
        directory(os.path.join(RESULTS_DIR, "bins/{coassembly}/metabat2"))
    input:
        contig=rules.filter_length.output,
        cov=rules.metabat2_mapping.output
    conda:
        os.path.join(ENV_DIR, "binning_meta.yaml")
    threads:
        config["metabat2"]["threads"]
    log:
        out=os.path.join(RESULTS_DIR, "logs/metabat2/{coassembly}.out.log"),
        err=os.path.join(RESULTS_DIR, "logs/metabat2/{coassembly}.err.log")
    message:
        "Running metabat2 to obtain bins"
    shell:
        "(date && metabat2 -i {input.contig} -a {input.cov} -o {output}/metabat -t {threads} && date) 2> {log.err} > {log.out}"

# Second binning tool: concoct
rule concoct_prepare:
    output:
        bed=os.path.join(RESULTS_DIR,"bins/{coassembly}/{coassembly}_10k.bed"),
        cont=os.path.join(RESULTS_DIR,"bins/{coassembly}/{coassembly}_10k.fa"),
        cov=os.path.join(RESULTS_DIR,"bins/{coassembly}/{coassembly}_concoct_cov.txt")
    input:
        contig=rules.filter_length.output,
        bam=expand(os.path.join(RESULTS_DIR, "bins", "minimap2", "pairs_merged", "{{coassembly}}_vs_{coassembly_2}_sorted_mapping.bam"), coassembly_2=COASSEMBLIES_NO_CONTROLS_2)
    conda:
        os.path.join(ENV_DIR, "binning_concoct.yaml")
    log:
        out=os.path.join(RESULTS_DIR, "logs/concoct_prepare/{coassembly}.out.log"),
        err=os.path.join(RESULTS_DIR, "logs/concoct_prepare/{coassembly}.err.log")
    message:
        "Preparing files for Concoct"
    shell:
        "(date && cut_up_fasta.py {input.contig} -c 10000 -o 0 --merge_last -b {output.bed} > {output.cont} && "
        "concoct_coverage_table.py {output.bed} {input.bam} > {output.cov} && [[ -s {output.cov} ]] && "
        "date) 2> {log.err} > {log.out}"

rule concoct:
    output:
        os.path.join(RESULTS_DIR,"bins/{coassembly}/concoct/concoct_clustering_merged.csv")
    input:
        contig=rules.concoct_prepare.output.cont,
        cov=rules.concoct_prepare.output.cov
    conda:
        os.path.join(ENV_DIR, "binning_concoct.yaml")
    threads:
        config["concoct"]["threads"]
    log:
        out=os.path.join(RESULTS_DIR, "logs/concoct/{coassembly}.out.log"),
        err=os.path.join(RESULTS_DIR, "logs/concoct/{coassembly}.err.log")
    message:
        "Running concoct to obtain bins"
    shell:
        "(date && concoct --composition_file {input.contig} --coverage_file {input.cov} -b $(dirname {output})/concoct -t {threads} && "
        "merge_cutup_clustering.py $(dirname {output})/concoct_clustering_gt1000.csv > {output} && "
        "date) 2> {log.err} > {log.out}"

# Third binning tool: metabinner
rule metabinner_install:
    output:
        dbs=directory(os.path.join(RESULTS_DIR, "dbs", "MetaBinner"))
    conda:
        os.path.join(ENV_DIR, "binning_meta.yaml")
    shell:
        "git clone https://github.com/ziyewang/MetaBinner.git &> /dev/null && "
        "mv MetaBinner $(dirname {output.dbs})"

rule metabinner_coverage:
    output:
        temp=temp(os.path.join(RESULTS_DIR, "bins/{coassembly}/{coassembly}_metabinner_temp.txt")),
        final=os.path.join(RESULTS_DIR, "bins/{coassembly}/{coassembly}_metabinner_cov.txt")
    input:
        expand(os.path.join(RESULTS_DIR, "bins", "minimap2", "pairs_merged", "{{coassembly}}_vs_{coassembly_2}_sorted_mapping.bam"), coassembly_2=COASSEMBLIES_NO_CONTROLS_2)
    conda:
        os.path.join(ENV_DIR, "binning_meta.yaml")
    threads:
        config["metabinner"]["threads"]
    log:
        out=os.path.join(RESULTS_DIR, "logs/metabinner_mapping/{coassembly}.out.log"),
        err=os.path.join(RESULTS_DIR, "logs/metabinner_mapping/{coassembly}.err.log")
    message:
        "Running the first part of metabinner to estimate the coverage"
    shell:
        """
        (date && jgi_summarize_bam_contig_depths --noIntraDepthVariance --outputDepth {output.temp} {input} && 
        cat {output.temp} | awk '{{if ($2>{config[metabinner][length]}) print $0 }}' | cut -f -1,4- > {output.final} && 
        date) 2> {log.err} > {log.out}
        """

rule metabinner_prepare:
    output:
        cont_t=temp(os.path.join(RESULTS_DIR, "megahit", "{coassembly}_megahit", "{coassembly}.filtered.renamed.contigs_" + str(config["metabinner"]["length"]) + ".fa")),       
        cont=os.path.join(RESULTS_DIR, "bins", "{coassembly}", "{coassembly}_metabinner_" + str(config["metabinner"]["length"]) +".fa"),        
        kmer_t=temp(os.path.join(RESULTS_DIR, "megahit", "{coassembly}_megahit", "{coassembly}.filtered.renamed.contigs_kmer_4_f" + str(config["metabinner"]["length"]) + ".csv")),
        kmer=os.path.join(RESULTS_DIR, "bins", "{coassembly}", "{coassembly}_kmer_4_f" + str(config["metabinner"]["length"]) + ".csv")
    input:
        contig=rules.filter_length.output,
        bin=rules.metabinner_install.output.dbs
    conda:
        os.path.join(ENV_DIR, "binning_meta.yaml")
    log:
        out=os.path.join(RESULTS_DIR, "logs/metabinner_prepare/{coassembly}.out.log"),
        err=os.path.join(RESULTS_DIR, "logs/metabinner_prepare/{coassembly}.err.log")
    message:
        "Prepare fasta and kmer file for Metabinner"
    shell:
        "(date && python {input.bin}/scripts/Filter_tooshort.py {input.contig} {config[metabinner][length]} && "
        "cp {output.cont_t} {output.cont} && " 
        "python {input.bin}/scripts/gen_kmer.py {input.contig} {config[metabinner][length]} 4 && "
        "cp {output.kmer_t} {output.kmer} && date) 2> {log.err} > {log.out}"

rule metabinner:
    output:
        os.path.join(RESULTS_DIR, "bins/{coassembly}/metabinner/metabinner_result.tsv")
    input:
        cont=rules.metabinner_prepare.output.cont,
        cov=rules.metabinner_coverage.output.final,
        kmer=rules.metabinner_prepare.output.kmer,    
        path=rules.metabinner_install.output.dbs
    conda:
        os.path.join(ENV_DIR, "binning_meta.yaml")
    log:
        out=os.path.join(RESULTS_DIR, "logs/metabinner/{coassembly}.out.log"),
        err=os.path.join(RESULTS_DIR, "logs/metabinner/{coassembly}.err.log")
    threads:
        config["metabinner"]["threads"]
    message:
        "Running Metabinner"
    shell:
        "(date && run_metabinner.sh -a {input.cont} -d {input.cov} -k {input.kmer} -p {input.path} -o $(dirname {output}) -t {threads} -s huge && "
        "mv $(dirname {output})/metabinner_res/* $(dirname {output}) && "
        "rm -r $(dirname {output})/metabinner_res/ $(dirname {output})/intermediate_result $(dirname {output})/unitem_profile $(dirname {output})/ensemble_res "
        "&& date) 2> {log.err} > {log.out}"
