# Merge all COBRA results for a combined CheckV quality check
rule second_checkv:
    output: 
        viruses = os.path.join(RESULTS_DIR, "second_checkv", "viruses_post_cobra.fna"),
        checkv = os.path.join(RESULTS_DIR, "second_checkv", "viruses_post_cobra_checkv", "quality_summary.tsv"),
    input:
        cobra = expand(os.path.join(RESULTS_DIR, "cobra", "{coassembly}_cobra", "COBRA_joining_summary.txt"), coassembly=COASSEMBLIES_NO_CONTROLS),
        db = rules.db_checkv.output,
    conda: os.path.join(ENV_DIR, "viral_detection.yaml")
    log: os.path.join(RESULTS_DIR, "logs", "second_checkv.log")
    message: "Running the second CheckV (post COBRA)"
    shell:
        """(date && cat {input.cobra} > {output.viruses} &&
        checkv end_to_end -d $(dirname $(dirname {input.db})) {output.viruses} $(dirname {output.checkv}) 
        && date) &> {log}"""

# Extracting HQ (pro)viruses from second checkV
rule high_quality_second_checkv:
    output:
        list_HQ = os.path.join(RESULTS_DIR, "second_checkv", "HQ_viruses.txt"),
        fna_HQ = os.path.join(RESULTS_DIR, "second_checkv", "HQ_viruses.fna"),
        temp_proviruses = temp(os.path.join(RESULTS_DIR, "second_checkv", "temp_HQ_proviruses.txt")),
        list_HQ_proviruses = os.path.join(RESULTS_DIR, "second_checkv", "HQ_proviruses.txt"),
        fna_HQ_proviruses = os.path.join(RESULTS_DIR, "second_checkv", "HQ_proviruses.fna"),
    input:
        quality = os.path.join(RESULTS_DIR, "second_checkv", "viruses_post_cobra_checkv", "quality_summary.tsv"),
    conda: os.path.join(ENV_DIR, "viral_detection.yaml")
    message: "Extracting HQ (pro)viruses from second checkV"
    shell:
        """
        grep -P "High-quality\tHigh-quality" {input.quality} | grep "No" | cut -f 1 > {output.list_HQ} &&
        seqtk subseq "$(dirname {input.quality})/viruses.fna" {output.list_HQ} > {output.fna_HQ};

        grep -P "High-quality\tHigh-quality" {input.quality} | grep "Yes" | cut -f 1,2 > {output.temp_proviruses} &&
        sed -i 's/\t/|.*\//g' {output.temp_proviruses} &&
        grep -E -f {output.temp_proviruses} "$(dirname {input.quality})/proviruses.txt" > {output.list_HQ_proviruses} &&
        seqtk subseq "$(dirname {input.quality})/proviruses.fna" {output.list_HQ_proviruses} > {output.fna_HQ_proviruses};
        """

rule final_viral_dataset:
    output:
        viruses_with_duplicates = temp(os.path.join(RESULTS_DIR, "final_set_virus", "HQ_viruses_with_duplicates.fna")),
        viruses_no_duplicates = os.path.join(RESULTS_DIR, "final_set_virus", "HQ_viruses_no_duplicates.fna"),
    input:
        viruses_checkv1 = os.path.join(RESULTS_DIR, "first_checkv", "HQ_viruses.fna"),
        proviruses_checkv1 = os.path.join(RESULTS_DIR, "first_checkv", "HQ_proviruses.fna"),
        viruses_checkv1 = os.path.join(RESULTS_DIR, "second_checkv", "HQ_viruses.fna"),
        proviruses_checkv1 = os.path.join(RESULTS_DIR, "second_checkv", "HQ_proviruses.fna"),
    conda: os.path.join(ENV_DIR, "viral_detection.yaml")
    message: "Establishing final list of viruses (not dereplicated yet)"
    shell:
        """
        cat {input.viruses_checkv1} {input.proviruses_checkv1} {input.viruses_checkv2} {input.proviruses_checkv2} > {output.viruses_with_duplicates} &&
        seqkit rmdup -n {output.viruses_with_duplicates} > {output.viruses_no_duplicates}
        """

# Constitution of final viral dataset
rule final_viral_dataset:
    output:
        viruses_with_duplicates = temp(os.path.join(RESULTS_DIR, "final_set_virus", "HQ_viruses_with_duplicates.fna")),
        viruses_no_duplicates = os.path.join(RESULTS_DIR, "final_set_virus", "HQ_viruses_no_duplicates.fna"),
    input:
        viruses_checkv1 = os.path.join(RESULTS_DIR, "first_checkv", "HQ_viruses.fna"),
        proviruses_checkv1 = os.path.join(RESULTS_DIR, "first_checkv", "HQ_proviruses.fna"),
        viruses_checkv2 = os.path.join(RESULTS_DIR, "second_checkv", "HQ_viruses.fna"),
        proviruses_checkv2 = os.path.join(RESULTS_DIR, "second_checkv", "HQ_proviruses.fna"),
    conda: os.path.join(ENV_DIR, "viral_detection.yaml")
    message: "Establishing final list of viruses (not dereplicated yet)"
    shell:
        """
        cat {input.viruses_checkv1} {input.proviruses_checkv1} {input.viruses_checkv2} {input.proviruses_checkv2} > {output.viruses_with_duplicates} &&
        seqkit rmdup -n {output.viruses_with_duplicates} > {output.viruses_no_duplicates}
        """

# Compiling final statistics of viral dataset constitution
rule statistics_second_checkv:
    output: os.path.join(RESULTS_DIR, "second_checkv", "statistics_post_COBRA.csv")
    input:
        quality1 = os.path.join(RESULTS_DIR, "first_checkv"),
        viruses_checkv1 = os.path.join(RESULTS_DIR, "first_checkv", "HQ_viruses.fna"),
        proviruses_checkv1 = os.path.join(RESULTS_DIR, "first_checkv", "HQ_proviruses.fna"),
        cobra = os.path.join(RESULTS_DIR, "second_checkv", "viruses_post_cobra.fna"),
        quality2 = os.path.join(RESULTS_DIR, "second_checkv", "quality_summary.tsv"),
        viruses_with_duplicates = temp(os.path.join(RESULTS_DIR, "final_set_virus", "HQ_viruses_with_duplicates.fna")),
        viruses_no_duplicates = os.path.join(RESULTS_DIR, "final_set_virus", "HQ_viruses_no_duplicates.fna"),
    message: "Computing statistics of the second CheckV"
    shell:
        """
        echo "#input_checkv1;#complete_checkv1;#HQ_viruses_checkv1;#HQ_proviruses_checkv1;#input_checkv2;#complete_checkv2;#HQ_checkv2;#total_checkv2;#total_checkv1and2;"#total_no_duplicates" > {output}

        ncontigs1=$(find {input.quality1} -name "quality_summary.tsv" -exec tail +2 {} | wc -l);
        complete1=$(find {input.quality1} -name "quality_summary.tsv" -exec grep "Complete" {} + | wc -l);
        HQ_viruses1=$(grep ">" {input.viruses_checkv1} | wc -l);
        HQ_proviruses1=$(grep ">" {input.proviruses_checkv1} | wc -l);

        ncontigscobra=$(grep ">" {input.cobra} | wc -l);
        complete2=$(grep "Complete" {input.quality} | wc -l);
        HQ2=$(grep -P "High-quality\tHigh-quality" {input.quality} | wc -l);
        total2=$(grep "High-quality" {input.quality} | wc -l);

        total1and2=$(grep ">" {input.viruses_with_duplicates} | wc -l);
        total1and2_dedup=$(grep ">" {input.viruses_no_duplicates} | wc -l);
        echo "$ncontigs1;$complete1;$HQ_viruses1;$HQ_proviruses1;$ncontigscobra;$complete2;$HQ2;$total2;$total1and2;$total1and2_dedup" >> {output}
        """
