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
        """(date && megahit --k-min 21 --k-max 255 --k-step 6 -t {threads} -f -o $(dirname {output}) --out-prefix {wildcards.assembly} -1 {input.reads1} -2 {input.reads2} && date) &> {log}"""

rule rename_contigs:
    output: os.path.join(RESULTS_DIR, "megahit", "{assembly}_megahit", "{assembly}.renamed.contigs.fa")
    input: os.path.join(RESULTS_DIR, "megahit", "{assembly}_megahit", "{assembly}.contigs.fa")
    message: "Running renaming of MEGAHIT"
    shell:
        """sed -E 's/>k.*?_/>{wildcards.assembly}_/g' {input} | sed -E 's/ flag=.*$//g' > {output}"""

rule statistics_megahit:
    output: os.path.join(RESULTS_DIR, "statistics", "statistics_megahit.csv")
    input: expand(os.path.join(RESULTS_DIR, "megahit", "{assembly}_megahit", "{assembly}.renamed.contigs.fa"), assembly=SAMPLES)
    log: os.path.join(RESULTS_DIR, "logs", "statistics_megahit.log")
    message: "Computing statistics of MEGAHIT for all samples"
    shell:
        """
        echo "File 1000 2000 5000 10000 20000 50000 100000" > {output}
        
        for f in {input}; do 
            total="$(basename $f) "
	        for length in 1000 2000 5000 10000 20000 50000 100000; do
                nb_contigs=$(awk -v len="$length" '/^>/ {{ if (length(seq) > len) {{print ">"}} seq=""; next }} {{ seq = seq $0 }} END {{ if (length(seq) > len) {{print ">"}} }}' $f | (grep -q "^>" && grep -c "^>" || echo 0))
                total+="$nb_contigs "
            done
	        echo $total
        done >> {output}
        """
