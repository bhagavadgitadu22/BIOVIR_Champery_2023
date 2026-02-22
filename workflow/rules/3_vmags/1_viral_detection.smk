rule all_combined_viruses:
    input: expand(os.path.join(RESULTS_DIR, "viruses", "combined_viruses", "combined_viruses_with_circularity_fixed_{assembly}.fasta"), assembly=SAMPLES_VIR)
    output: os.path.join(RESULTS_DIR, "viruses", "final_set_virus", "all_viruses_no_duplicates.fna")
    log: os.path.join(RESULTS_DIR, "logs", "combining_all_viral_sequences.log")
    message: "Combining all viral sequences from all samples and removing duplicates"
    shell:
        """(date && cat {input} > {output} && date) &> {log}"""

# Look for viruses only in contigs bigger than 5kbp
rule filter_length_5000_all:
    input: expand(os.path.join(RESULTS_DIR, "megahit", "{sample}_{type}_megahit", "{sample}_{type}.filtered5000.renamed.contigs.fa"), sample=SAMPLES, type=["MG", "VG"])

rule filter_length_5000:
    output: os.path.join(RESULTS_DIR, "megahit", "{sample}_{type}_megahit", "{sample}_{type}.filtered5000.renamed.contigs.fa")
    input: os.path.join(RESULTS_DIR, "megahit", "{sample}_{type}_megahit", "{sample}_{type}.renamed.contigs.fa")
    conda: os.path.join(ENV_DIR, "viral_detection.yaml")
    threads: config["filter_length"]["threads"]
    log: os.path.join(RESULTS_DIR, "logs/mapping/assembly_subsampled_{sample}_{type}.log")
    message: "Remove contigs less than 5.0kb"
    shell:
        """(date && seqkit seq -j {threads} --remove-gaps -o {output} -m 5000 {input} && date) &> {log}"""

# VIBRANT: output list of viruses including some proviruses whose names were changed compared to original contigs
rule vibrant:
    output: os.path.join(RESULTS_DIR, "viruses", "vibrant", "VIBRANT_{sample}_{type}.filtered5000.renamed.contigs", "VIBRANT_phages_{sample}_{type}.filtered5000.renamed.contigs", "{sample}_{type}.filtered5000.renamed.contigs.phages_combined.fna")
    input: 
        assembly = rules.filter_length_5000.output,
        #db = rules.db_vibrant.output,
        db = "/work/river/Databases/Vibrant/databases",
        db2 = "/work/river/Databases/Vibrant/files"
    params:
        virome = lambda wildcards: "-virome" if wildcards.type == "VG" else ""
    conda: os.path.join(ENV_DIR, "viral_detection.yaml")
    threads: config['vibrant']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "{sample}_{type}_vibrant.log")
    message: "Running VIBRANT"
    shell:
        """(date && VIBRANT_run.py -t {threads} -i {input.assembly} -d {input.db} -m {input.db2} -folder $(dirname $(dirname $(dirname {output}))) {params.virome} && date) &> {log}"""

rule genomad:
    output: os.path.join(RESULTS_DIR, "viruses", "genomad", "geNomad_{sample}_{type}.filtered5000.renamed.contigs", "{sample}_{type}.filtered5000.renamed.contigs_summary", "{sample}_{type}.filtered5000.renamed.contigs_virus.fna")
    input: 
        assembly = rules.filter_length_5000.output,
        #db = rules.db_genomad.output,
        db = "/work/river/Databases/genomad_db/genomad_marker_metadata.tsv",
    params:
        virome = lambda wildcards: "virome" if wildcards.type == "VG" else "metagenome"
    conda: os.path.join(ENV_DIR, "viral_taxonomy.yaml")
    threads: config['genomad']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "{sample}_{type}_genomad.log")
    message: "Finding extra viruses with geNomad"
    shell:
        "(date && genomad end-to-end --threads {threads} --enable-score-calibration --composition {params.virome} --max-fdr 0.05 {input.assembly} $(dirname $(dirname {output})) $(dirname {input.db}) && date) &> {log}"

# BEREN and gvclass for eukaryotic viruses (giant viruses and Preplasmiviricota)
rule beren:
    output: 
        tmp_dir = temp(directory(os.path.join(RESULTS_DIR, "viruses", "beren", "{sample}_{type}_beren_tmp"))),
        giant_contigs = os.path.join(RESULTS_DIR, "viruses", "beren", "{sample}_{type}_beren", "Final_Results", "NCLDV_Contigs.fasta"),
        preplasmiviricota_contigs = os.path.join(RESULTS_DIR, "viruses", "beren", "{sample}_{type}_beren", "Final_Results", "PPV_Good_Regions.fa"),
    input: 
        assembly = rules.filter_length_5000.output,
        #beren_setup = rules.beren_install.output,
        beren_setup = "/work/river/Databases/BEREN",
    conda: os.path.join(ENV_DIR, "beren.yaml")
    threads: config['beren']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "{sample}_{type}_beren.log")
    message: "Running BEREN to detect eukaryotic viruses"
    shell:
        """
        (date && cp -r {input.beren_setup} {output.tmp_dir} && cd {output.tmp_dir} &&
        rm -rf $(dirname $(dirname {output.giant_contigs}))/01_NCLDV_contigs && 
        rm -rf $(dirname $(dirname {output.giant_contigs}))/06_Virophage &&
        rm -rf $(dirname $(dirname {output.giant_contigs}))/Final_Results && 
        python BEREN.py -i {input.assembly} -o $(dirname $(dirname {output.giant_contigs})) -m NCLDV_contigs,PPV -t {threads} && 
        date) &> {log}"""

rule gvclass_install: 
    output: os.path.join(DATABASES_DIR, "gvclass", ".gvclass_ready") 
    conda: os.path.join(ENV_DIR, "gvclass.yaml") 
    log: os.path.join(RESULTS_DIR, "logs", "setup_gvclass.log") 
    message: "Setting up GVclass: cloning repository" 
    shell: 
        """ 
        (date && cd $(dirname $(dirname {output})) && 
        curl -fsSL https://pixi.sh/install.sh | bash && 
        export PATH="$HOME/.pixi/bin:$PATH" && 
        git clone https://github.com/NeLLi-team/gvclass.git && 
        cd gvclass && pixi install && touch {output} && date) &> {log} """

rule gvclass:
    output: os.path.join(RESULTS_DIR, "viruses", "gvclass", "gvclass_{sample}_{type}", "gvclass_summary.csv")
    input: 
        assembly = rules.filter_length_5000.output,
        setup = rules.gvclass_install.output,
        db = "/work/river/Databases/gvclass_db"
    conda: os.path.join(ENV_DIR, "gvclass.yaml")
    threads: config['vibrant']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "{sample}_{type}_gvclass.log")
    message: "Classifying viruses with gvclass"
    shell:
        """(date && cd $(dirname {input.setup}) &&
        pixi run gvclass --contigs {input.assembly} -o $(dirname {output}) --database {input.db} -t {threads} && date) &> {log}"""

# Combining viral sequences found with all tools
rule combine_viral_sequences:
    output: 
        combined_viruses_not_derep = temp(os.path.join(RESULTS_DIR, "viruses", "combined_viruses", "combined_viruses_{sample}_{type}_not_derep.fna")),
        combined_viruses = os.path.join(RESULTS_DIR, "viruses", "combined_viruses", "combined_viruses_{sample}_{type}.fna"),
    input:
        vibrant = rules.vibrant.output,
        genomad = rules.genomad.output,
        #beren_giants = rules.beren.output.giant_contigs,
        #beren_polintons = rules.beren.output.preplasmiviricota_contigs,
        gvclass = rules.gvclass.output
    conda: os.path.join(ENV_DIR, "viral_detection.yaml")
    log: os.path.join(RESULTS_DIR, "logs", "{sample}_{type}_combined_viruses.log")
    message: "Combining viruses"
    shell:
        """(date && cat {input.vibrant} {input.genomad} {input.gvclass} > {output.combined_viruses_not_derep} && 
        seqkit rmdup -n {output.combined_viruses_not_derep} > {output.combined_viruses} && date) &> {log}"""        

rule fix_circular_viral_contigs:
    output:
        corrected = os.path.join(RESULTS_DIR, "viruses", "combined_viruses", "combined_viruses_with_circularity_fixed_{sample}_{type}.fasta"),
        concatemer_report = os.path.join(RESULTS_DIR, "viruses", "combined_viruses", "breaking_concatemers_{sample}_{type}.csv"),
        dtr_report = os.path.join(RESULTS_DIR, "viruses", "combined_viruses", "breaking_dtr_{sample}_{type}.csv")
    input: rules.combine_viral_sequences.output.combined_viruses
    conda: os.path.join(ENV_DIR, "viral_detection.yaml")
    threads: config['blast']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "{sample}_{type}_fix_circular_viral_contigs.log")
    shell:
        r"""
        (date &&
        python scripts/correct_phage_contigs.py --threads {threads} --fasta {input} --out_fasta {output.corrected} --out_concatemer_report {output.concatemer_report} --out_dtr_report {output.dtr_report} &&
        date) &> {log}
        """
