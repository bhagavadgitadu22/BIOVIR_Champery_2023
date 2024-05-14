# Merge all vrhyme results for a combined CheckV quality check
rule concat_viruses_vrhyme:
    output: os.path.join(RESULTS_DIR, "viruses", "third_checkv_vrhyme", "viruses_post_vrhyme.fna")
    input: 
        vRhyme_bio = os.path.join(RESULTS_DIR, "viruses", "vrhyme", "Biofilm_vrhyme", "Biofilm_vRhyme_joined_bins.fasta"),
        vRhyme_wat = os.path.join(RESULTS_DIR, "viruses", "vrhyme", "Water_vrhyme", "Water_vRhyme_joined_bins.fasta"),
    shell: 
        """cat {input.vRhyme_bio} {input.vRhyme_wat} > {output}"""

rule third_checkv:
    output: 
        checkv_quality = os.path.join(RESULTS_DIR, "viruses", "third_checkv_vrhyme", "viruses_post_vrhyme_checkv", "quality_summary.tsv"),
        checkv_proviruses = os.path.join(RESULTS_DIR, "viruses", "third_checkv_vrhyme", "viruses_post_vrhyme_checkv", "proviruses.fna"),
    input:
        viruses = rules.concat_viruses_vrhyme.output,
        db = rules.db_checkv.output,
    conda: os.path.join(ENV_DIR, "viral_detection.yaml")
    threads: config['checkv']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "third_checkv_vrhyme.log")
    message: "Running the third CheckV (post vrhyme)"
    shell:
        """(date && checkv end_to_end -t {threads} -d $(dirname $(dirname {input.db})) {input.viruses} $(dirname {output.checkv_quality}) && date) &> {log}"""

# Extracting HQ (pro)viruses from second checkV
rule list_proviruses_checkv3_vrhyme:
    output: os.path.join(RESULTS_DIR, "viruses", "third_checkv_vrhyme", "viruses_post_vrhyme_checkv", "proviruses.txt")
    input: os.path.join(RESULTS_DIR, "viruses", "third_checkv_vrhyme", "viruses_post_vrhyme_checkv", "proviruses.fna")
    shell: 
        """grep ">" {input} | sed 's/>//g' > {output} || touch {output}"""

rule list_HQ_checkv3_vrhyme:
    output:
        list_HQ = os.path.join(RESULTS_DIR, "viruses", "third_checkv_vrhyme", "all_HQ_viruses.txt"),
        temp_proviruses = temp(os.path.join(RESULTS_DIR, "viruses", "third_checkv_vrhyme", "temp_HQ_proviruses.txt")),
        list_HQ_proviruses = os.path.join(RESULTS_DIR, "viruses", "third_checkv_vrhyme", "all_HQ_proviruses.txt"),
    input:
        quality = os.path.join(RESULTS_DIR, "viruses", "third_checkv_vrhyme", "viruses_post_vrhyme_checkv", "quality_summary.tsv"),
        proviruses = os.path.join(RESULTS_DIR, "viruses", "third_checkv_vrhyme", "viruses_post_vrhyme_checkv", "proviruses.txt")
    message: "Extracting list of HQ (pro)viruses from third checkV"
    shell:
        """
        grep -q -E "No.*High" {input.quality} && grep -E "No.*High" {input.quality} | cut -f 1 > {output.list_HQ} || echo "" > {output.list_HQ};
        
        grep -q -E "Yes.*High" {input.quality} && grep -E "Yes.*High" {input.quality} | cut -f 1,2 > {output.temp_proviruses} || echo "No contigs" > {output.temp_proviruses}
        sed -i 's/\t/|.*\//g' {output.temp_proviruses}
        grep -q -E -f {output.temp_proviruses} {input.proviruses} && grep -E -f {output.temp_proviruses} "$(dirname {input.quality})/proviruses.txt" > {output.list_HQ_proviruses};
        """

rule seq_HQ_checkv3_vrhyme:
    output:
        fna_HQ = os.path.join(RESULTS_DIR, "viruses", "third_checkv_vrhyme", "all_HQ_viruses.fna"),
        fna_HQ_proviruses = os.path.join(RESULTS_DIR, "viruses", "third_checkv_vrhyme", "all_HQ_proviruses.fna"),
    input:
        quality = os.path.join(RESULTS_DIR, "viruses", "third_checkv_vrhyme", "viruses_post_vrhyme_checkv", "quality_summary.tsv"),
        list_HQ = os.path.join(RESULTS_DIR, "viruses", "third_checkv_vrhyme", "all_HQ_viruses.txt"),
        list_HQ_proviruses = os.path.join(RESULTS_DIR, "viruses", "third_checkv_vrhyme", "all_HQ_proviruses.txt"),
    conda: os.path.join(ENV_DIR, "viral_detection.yaml")
    message: "Extracting sequences of HQ (pro)viruses from third checkV"
    shell:
        """
        seqtk subseq "$(dirname {input.quality})/viruses.fna" {input.list_HQ} > {output.fna_HQ};
        sed -i 's/ /_/g' "$(dirname {input.quality})/proviruses.fna" && sed -i 's/ /_/g' {input.list_HQ_proviruses} &&
        seqtk subseq "$(dirname {input.quality})/proviruses.fna" {input.list_HQ_proviruses} > {output.fna_HQ_proviruses};
        """

# Constitution of final viral dataset
rule final_viral_dataset_vrhyme:
    output:
        viruses_with_duplicates = os.path.join(RESULTS_DIR, "viruses", "final_set_virus_vrhyme", "HQ_viruses_with_duplicates.fna"),
        viruses_no_duplicates = os.path.join(RESULTS_DIR, "viruses", "final_set_virus_vrhyme", "HQ_viruses_no_duplicates.fna"),
    input:
        viruses_checkv1 = os.path.join(RESULTS_DIR, "viruses", "first_checkv", "all_HQ_viruses.fna"),
        proviruses_checkv1 = os.path.join(RESULTS_DIR, "viruses", "first_checkv", "all_HQ_proviruses.fna"),
        viruses_checkv2 = os.path.join(RESULTS_DIR, "viruses", "second_checkv_vrhyme", "all_HQ_viruses.fna"),
        proviruses_checkv2 = os.path.join(RESULTS_DIR, "viruses", "second_checkv_vrhyme", "all_HQ_proviruses.fna"),
        viruses_checkv3 = os.path.join(RESULTS_DIR, "viruses", "third_checkv_vrhyme", "all_HQ_viruses.fna"),
        proviruses_checkv3 = os.path.join(RESULTS_DIR, "viruses", "third_checkv_vrhyme", "all_HQ_proviruses.fna"),
    conda: os.path.join(ENV_DIR, "viral_detection.yaml")
    message: "Establishing final list of viruses (not dereplicated yet)"
    shell:
        """
        cat {input.viruses_checkv1} {input.proviruses_checkv1} {input.viruses_checkv2} {input.proviruses_checkv2} {input.viruses_checkv3} {input.proviruses_checkv3} > {output.viruses_with_duplicates} &&
        seqkit rmdup -n {output.viruses_with_duplicates} > {output.viruses_no_duplicates}
        """

# Compiling final statistics of viral dataset constitution
rule statistics_third_checkv:
    output: os.path.join(RESULTS_DIR, "statistics", "statistics_post_vRhyme.csv")
    input:
        quality1 = os.path.join(RESULTS_DIR, "viruses", "first_checkv"),
        viruses_checkv1 = os.path.join(RESULTS_DIR, "viruses", "first_checkv", "all_HQ_viruses.fna"),
        proviruses_checkv1 = os.path.join(RESULTS_DIR, "viruses", "first_checkv", "all_HQ_proviruses.fna"),
        quality2 = os.path.join(RESULTS_DIR, "viruses", "second_checkv"),
        viruses_checkv2 = os.path.join(RESULTS_DIR, "viruses", "second_checkv", "all_HQ_viruses.fna"),
        proviruses_checkv2 = os.path.join(RESULTS_DIR, "viruses", "second_checkv", "all_HQ_proviruses.fna"),
        vrhyme = os.path.join(RESULTS_DIR, "viruses", "third_checkv_vrhyme", "viruses_post_vrhyme.fna"),
        quality3 = os.path.join(RESULTS_DIR, "viruses", "third_checkv_vrhyme", "viruses_post_vrhyme_checkv", "quality_summary.tsv"),
        viruses_with_duplicates = os.path.join(RESULTS_DIR, "viruses", "final_set_virus_vrhyme", "HQ_viruses_with_duplicates.fna"),
        viruses_no_duplicates = os.path.join(RESULTS_DIR, "viruses", "final_set_virus_vrhyme", "HQ_viruses_no_duplicates.fna"),
    message: "Computing statistics of the third CheckV"
    shell:
        """
        echo "#input_checkv1;#complete_checkv1;#all_HQ_checkv1;#input_checkv2;#input_checkv2;#complete_checkv2;#all_HQ_checkv2;#input_checkv3;#complete_checkv3;#all_HQ_checkv3;#total_checkv123;#total_nodup_checkv123" > {output}

        ncontigs1=$(find {input.quality1} -name "quality_summary.tsv" -exec tail -n +2 {{}} \; | wc -l);
        complete1=$(find {input.quality1} -name "quality_summary.tsv" -exec grep -c "Complete" {{}} \; | awk '{{sum+=$1}} END {{print sum}}');
        HQ1=$(find {input.quality1} -name "quality_summary.tsv" -exec grep -c "High-quality" {{}} \; | awk '{{sum+=$1}} END {{print sum}}');

        ncontigs2=$(find {input.quality2} -name "quality_summary.tsv" -exec tail -n +2 {{}} \; | wc -l);
        complete2=$(find {input.quality2} -name "quality_summary.tsv" -exec grep -c "Complete" {{}} \; | awk '{{sum+=$1}} END {{print sum}}');
        HQ2=$(find {input.quality2} -name "quality_summary.tsv" -exec grep -c "High-quality" {{}} \; | awk '{{sum+=$1}} END {{print sum}}');

        ncontigsvrhyme=$(grep -q ">" {input.vrhyme} && grep ">" {input.vrhyme} | wc -l || echo 0);
        complete3=$(grep -q "Complete" {input.quality3} && grep "Complete" {input.quality3} | wc -l || echo 0);
        HQ3=$(grep -q "High-quality" {input.quality3} && grep "High-quality" {input.quality3} | wc -l || echo 0);

        total123=$(grep ">" {input.viruses_with_duplicates} | wc -l);
        total123_dedup=$(grep ">" {input.viruses_no_duplicates} | wc -l);
        echo "$ncontigs1;$complete1;$HQ1;$ncontigs2;$complete2;$HQ2;$ncontigsvrhyme;$complete3;$HQ3;$total123;$total123_dedup" >> {output}
        """
