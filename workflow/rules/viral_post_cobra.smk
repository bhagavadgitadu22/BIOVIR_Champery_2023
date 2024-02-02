# Merge all COBRA results for a combined CheckV quality check
rule concat_viruses_cobra:
    output: os.path.join(RESULTS_DIR, "second_checkv", "viruses_post_cobra.fna")
    input: expand(os.path.join(RESULTS_DIR, "cobra", "{coassembly}_cobra"), coassembly=COASSEMBLIES_NO_CONTROLS)
    shell:
        """mkdir -p second_checkv;
        for dir in {input}; do
            cat $dir/COBRA_category_i_self_circular.fasta;
            cat $dir/COBRA_category_ii-a_extended_circular_unique.fasta;
            cat $dir/COBRA_category_ii-b_extended_partial_unique.fasta;
            cat $dir/COBRA_category_ii-c_extended_failed.fasta;
            cat $dir/COBRA_category_iii_orphan_end.fasta;
        done > {output}
        """

rule second_checkv:
    output: 
        checkv_quality = os.path.join(RESULTS_DIR, "second_checkv", "viruses_post_cobra_checkv", "quality_summary.tsv"),
        checkv_proviruses = os.path.join(RESULTS_DIR, "second_checkv", "viruses_post_cobra_checkv", "proviruses.fna"),
    input:
        viruses = rules.concat_viruses_cobra.output,
        db = rules.db_checkv.output,
    conda: os.path.join(ENV_DIR, "viral_detection.yaml")
    threads: config['checkv']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "second_checkv.log")
    message: "Running the second CheckV (post COBRA)"
    shell:
        """(date && checkv end_to_end -t {threads} -d $(dirname $(dirname {input.db})) {input.viruses} $(dirname {output.checkv_quality}) && date) &> {log}"""

# Extracting HQ (pro)viruses from second checkV
rule list_proviruses_checkv2:
    output: os.path.join(RESULTS_DIR, "second_checkv", "viruses_post_cobra_checkv", "proviruses.txt")
    input: os.path.join(RESULTS_DIR, "second_checkv", "viruses_post_cobra_checkv", "proviruses.fna")
    shell: 
        """grep ">" {input} | sed 's/>//g' > {output}"""

rule list_HQ_checkv2:
    output:
        list_HQ = os.path.join(RESULTS_DIR, "second_checkv", "all_HQ_viruses.txt"),
        temp_proviruses = temp(os.path.join(RESULTS_DIR, "second_checkv", "temp_HQ_proviruses.txt")),
        list_HQ_proviruses = os.path.join(RESULTS_DIR, "second_checkv", "all_HQ_proviruses.txt"),
    input:
        quality = os.path.join(RESULTS_DIR, "second_checkv", "viruses_post_cobra_checkv", "quality_summary.tsv"),
        proviruses = os.path.join(RESULTS_DIR, "second_checkv", "viruses_post_cobra_checkv", "proviruses.txt")
    message: "Extracting list of HQ (pro)viruses from second checkV"
    shell:
        """
        grep -q -E "No.*High-quality.*High-quality" {input.quality} && grep -q -E "No.*High-quality.*High-quality" {input.quality} | cut -f 1 > {output.list_HQ} || echo "" > {output.list_HQ};
        
        grep -q -E "Yes.*High-quality.*High-quality" {input.quality} && grep -E "Yes.*High-quality.*High-quality" {input.quality} | cut -f 1,2 > {output.temp_proviruses} || echo "No contigs" > {output.temp_proviruses}
        sed -i 's/\t/|.*\//g' {output.temp_proviruses}
        grep -q -E -f {output.temp_proviruses} {input.proviruses} && grep -E -f {output.temp_proviruses} "$(dirname {input.quality})/proviruses.txt" > {output.list_HQ_proviruses};
        """

rule seq_HQ_checkv2:
    output:
        fna_HQ = os.path.join(RESULTS_DIR, "second_checkv", "all_HQ_viruses.fna"),
        fna_HQ_proviruses = os.path.join(RESULTS_DIR, "second_checkv", "all_HQ_proviruses.fna"),
    input:
        quality = os.path.join(RESULTS_DIR, "second_checkv", "viruses_post_cobra_checkv", "quality_summary.tsv"),
        list_HQ = os.path.join(RESULTS_DIR, "second_checkv", "all_HQ_viruses.txt"),
        list_HQ_proviruses = os.path.join(RESULTS_DIR, "second_checkv", "all_HQ_proviruses.txt"),
    conda: os.path.join(ENV_DIR, "viral_detection.yaml")
    message: "Extracting sequences of HQ (pro)viruses from first checkV"
    shell:
        """
        seqtk subseq "$(dirname {input.quality})/viruses.fna" {input.list_HQ} > {output.fna_HQ};
        seqtk subseq "$(dirname {input.quality})/proviruses.fna" {input.list_HQ_proviruses} > {output.fna_HQ_proviruses};
        """

# Constitution of final viral dataset
rule final_viral_dataset:
    output:
        viruses_with_duplicates = temp(os.path.join(RESULTS_DIR, "final_set_virus", "HQ_viruses_with_duplicates.fna")),
        viruses_no_duplicates = os.path.join(RESULTS_DIR, "final_set_virus", "HQ_viruses_no_duplicates.fna"),
    input:
        viruses_checkv1 = os.path.join(RESULTS_DIR, "first_checkv", "all_HQ_viruses.fna"),
        proviruses_checkv1 = os.path.join(RESULTS_DIR, "first_checkv", "all_HQ_proviruses.fna"),
        viruses_checkv2 = os.path.join(RESULTS_DIR, "second_checkv", "all_HQ_viruses.fna"),
        proviruses_checkv2 = os.path.join(RESULTS_DIR, "second_checkv", "all_HQ_proviruses.fna"),
    conda: os.path.join(ENV_DIR, "viral_detection.yaml")
    message: "Establishing final list of viruses (not dereplicated yet)"
    shell:
        """
        cat {input.viruses_checkv1} {input.proviruses_checkv1} {input.viruses_checkv2} {input.proviruses_checkv2} > {output.viruses_with_duplicates} &&
        seqkit rmdup -n {output.viruses_with_duplicates} > {output.viruses_no_duplicates}
        """

# Compiling final statistics of viral dataset constitution
rule statistics_second_checkv:
    output: os.path.join(RESULTS_DIR, "statistics", "statistics_post_COBRA.csv")
    input:
        quality1 = os.path.join(RESULTS_DIR, "first_checkv"),
        viruses_checkv1 = os.path.join(RESULTS_DIR, "first_checkv", "all_HQ_viruses.fna"),
        proviruses_checkv1 = os.path.join(RESULTS_DIR, "first_checkv", "all_HQ_proviruses.fna"),
        cobra = os.path.join(RESULTS_DIR, "second_checkv", "viruses_post_cobra.fna"),
        quality2 = os.path.join(RESULTS_DIR, "second_checkv", "viruses_post_cobra_checkv", "quality_summary.tsv"),
        viruses_with_duplicates = os.path.join(RESULTS_DIR, "final_set_virus", "HQ_viruses_with_duplicates.fna"),
        viruses_no_duplicates = os.path.join(RESULTS_DIR, "final_set_virus", "HQ_viruses_no_duplicates.fna"),
    message: "Computing statistics of the second CheckV"
    shell:
        """
        echo "coucou";
        #echo "#input_checkv1;#complete_checkv1;#HQ_viruses_checkv1;#HQ_proviruses_checkv1;#input_checkv2;#complete_checkv2;#HQ_checkv2;#total_checkv2;#total_checkv1and2;"#total_no_duplicates" > {output}

        #ncontigs1=$(find {input.quality1} -name "quality_summary.tsv" -exec tail +2 {} | wc -l);
        #complete1=$(find {input.quality1} -name "quality_summary.tsv" -exec grep "Complete" {} + | wc -l);
        #HQ_viruses1=$(grep -q ">" {input.viruses_checkv1} && grep ">" {input.viruses_checkv1} | wc -l || echo 0);
        #HQ_proviruses1=$(grep -q ">" {input.proviruses_checkv1} && grep ">" {input.proviruses_checkv1} | wc -l || echo 0);

        #ncontigscobra=$(grep -q ">" {input.cobra} && grep ">" {input.cobra} | wc -l || echo 0);
        #complete2=$(grep -q "Complete" {input.quality} && grep "Complete" {input.quality} | wc -l || echo 0);
        #HQ2=$(grep -q -P "High-quality\tHigh-quality" {input.quality} && grep -P "High-quality\tHigh-quality" {input.quality} | wc -l || echo 0);
        #total2=$(grep -q "High-quality" {input.quality} && grep "High-quality" {input.quality} | wc -l || echo 0);

        #total1and2=$(grep ">" {input.viruses_with_duplicates} | wc -l);
        #total1and2_dedup=$(grep ">" {input.viruses_no_duplicates} | wc -l);
        #echo "$ncontigs1;$complete1;$HQ_viruses1;$HQ_proviruses1;$ncontigscobra;$complete2;$HQ2;$total2;$total1and2;$total1and2_dedup" >> {output}
        """

# Compiling final statistics of viral dataset constitution
rule statistics_second_checkv2:
    output: os.path.join(RESULTS_DIR, "statistics", "statistics_post_COBRA.csv")
    input:
        quality1 = os.path.join(RESULTS_DIR, "first_checkv"),
        viruses_checkv1 = os.path.join(RESULTS_DIR, "first_checkv", "all_HQ_viruses.fna"),
        proviruses_checkv1 = os.path.join(RESULTS_DIR, "first_checkv", "all_HQ_proviruses.fna"),
        cobra = os.path.join(RESULTS_DIR, "second_checkv", "viruses_post_cobra.fna"),
        quality2 = os.path.join(RESULTS_DIR, "second_checkv", "viruses_post_cobra_checkv", "quality_summary.tsv"),
        viruses_with_duplicates = os.path.join(RESULTS_DIR, "final_set_virus", "HQ_viruses_with_duplicates.fna"),
        viruses_no_duplicates = os.path.join(RESULTS_DIR, "final_set_virus", "HQ_viruses_no_duplicates.fna"),
    message: "Computing statistics of the second CheckV"
    shell:
        """
        echo "coucou";
        """
