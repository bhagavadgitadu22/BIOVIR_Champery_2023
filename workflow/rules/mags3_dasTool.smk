rule dastool:
    input:
       expand(os.path.join(RESULTS_DIR, "bins/{assembly}/dastool/das_DASTool_summary.tsv"), assembly = SAMPLES_MAG)

rule prepare_dasTool:
    output:
        metabatraw=temp(os.path.join(RESULTS_DIR, "bins/{assembly}/dastool/metabat_raw.tsv")),
        metabatout=os.path.join(RESULTS_DIR, "bins/{assembly}/dastool/metabat_das.tsv"),
        concoctout=os.path.join(RESULTS_DIR, "bins/{assembly}/dastool/concoct_das.tsv"),
        metabinnerout=os.path.join(RESULTS_DIR, "bins/{assembly}/dastool/metabinner_das.tsv")
    input:
        metabat=rules.metabat2.output,
        concoct=rules.concoct.output,
        metabinner=rules.metabinner.output
    conda: 
        os.path.join(ENV_DIR, "binning_das.yaml")
    log:
        out=os.path.join(RESULTS_DIR, "logs/prepare_dasTool/{assembly}.out.log"),
        err=os.path.join(RESULTS_DIR, "logs/prepare_dasTool/{assembly}.err.log")
    message:
        "Preparing files for DasTool"
    shell:
        """
        (date && Fasta_to_Contig2Bin.sh -e fa -i {input.metabat} > {output.metabatraw} && 
        perl -pe 's/metabat./{wildcards.assembly}_metabat_/g' {output.metabatraw} > {output.metabatout} && 
        perl -pe 's/\t/\t{wildcards.assembly}_metabinner_/g' {input.metabinner} > {output.metabinnerout} && 
        perl -pe 's/,/\t{wildcards.assembly}_concoct_/g' {input.concoct} | tail -n +2 > {output.concoctout} && date) 2> {log.err} > {log.out}
        """

rule dasTool_run:
    output:
        os.path.join(RESULTS_DIR, "bins/{assembly}/dastool/das_DASTool_summary.tsv")
    input:
        metabat=rules.prepare_dasTool.output.metabatout,
        concoct=rules.prepare_dasTool.output.concoctout,
        metabinner=rules.prepare_dasTool.output.metabinnerout,
        cont=rules.filter_length.output
    conda:
        os.path.join(ENV_DIR, "binning_das.yaml")
    log:
        out=os.path.join(RESULTS_DIR, "logs/dasTool/{assembly}.out.log"),
        err=os.path.join(RESULTS_DIR, "logs/dasTool/{assembly}.err.log")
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
