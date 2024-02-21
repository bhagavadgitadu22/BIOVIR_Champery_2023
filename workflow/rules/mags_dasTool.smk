rule dastool:
    input:
       expand(os.path.join(RESULTS_DIR, "bins/{coassembly}/dastool/das_DASTool_summary.tsv"), coassembly = COASSEMBLIES_NO_CONTROLS)

rule prepare_dasTool:
    output:
        metabatout=os.path.join(RESULTS_DIR, "bins/{coassembly}/dastool/metabat_das.tsv"),
        concoctout=os.path.join(RESULTS_DIR, "bins/{coassembly}/dastool/concoct_das.tsv"),
        metabinnerout=os.path.join(RESULTS_DIR, "bins/{coassembly}/dastool/metabinner_das.tsv")
    input:
        metabat=rules.metabat2.output,
        concoct=rules.concoct.output,
        metabinner=rules.metabinner.output
    conda: 
        os.path.join(ENV_DIR, "binning_das.yaml")
    log:
        out=os.path.join(RESULTS_DIR, "logs/prepare_dasTool/{coassembly}.out.log"),
        err=os.path.join(RESULTS_DIR, "logs/prepare_dasTool/{coassembly}.err.log")
    message:
        "Preparing files for DasTool"
    shell:
        """
        (date && Fasta_to_Contig2Bin.sh -e fa -i {input.metabat} > {output.metabatout} && 
        perl -pe 's/metabat./{wildcards.coassembly}_metabat_/g' {output.metabatout} > t.txt && mv t.txt {output.metabatout} && 
        perl -pe 's/\t/\t{wildcards.coassembly}_metabinner_/g' {input.metabinner} > {output.metabinnerout} && 
        perl -pe 's/,/\t{wildcards.coassembly}_concoct_/g' {input.concoct} | tail -n +2 > {output.concoctout} && date) 2> {log.err} > {log.out}
        """

rule dasTool_run:
    output:
        os.path.join(RESULTS_DIR, "bins/{coassembly}/dastool/das_DASTool_summary.tsv")
    input:
        metabat=rules.prepare_dasTool.output.metabatout,
        concoct=rules.prepare_dasTool.output.concoctout,
        metabinner=rules.prepare_dasTool.output.metabinnerout,
        cont=rules.rename_contigs.output
    conda:
        os.path.join(ENV_DIR, "binning_das.yaml")
    log:
        out=os.path.join(RESULTS_DIR, "logs/dasTool/{coassembly}.out.log"),
        err=os.path.join(RESULTS_DIR, "logs/dasTool/{coassembly}.err.log")
    threads:
        config["dasTool"]["threads"]
    message:
        "Running DasTool"
    shell:
        """
        (date && 
        DAS_Tool -i {input.concoct},{input.metabat},{input.metabinner} --score_threshold 0.3 -l concoct,metabat,metabinner -c {input.cont} -o $(dirname {output})/das --write_bins --search_engine diamond --threads {threads} && 
        date) 2> {log.err} > {log.out}        
        """
