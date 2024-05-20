rule third_checkv_completeness:
    output: os.path.join(RESULTS_DIR, "viruses", "third_checkv", "{assembly}_third_checkv", "completeness.tsv"),
    input:
        vrhyme = os.path.join(RESULTS_DIR, "viruses", "vrhyme", "{assembly}_vrhyme", "{assembly}_vRhyme_joined_bins.fasta"),
        db = rules.db_checkv.output,
    conda: os.path.join(ENV_DIR, "viral_detection.yaml")
    threads: config['checkv']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "{assembly}_third_checkv_completeness.log")
    message: "Running the third CheckV per assembly - completeness"
    shell:
        """(date && checkv completeness -t {threads} -d $(dirname $(dirname {input.db})) {input.vrhyme} $(dirname {output}) && date) &> {log}"""

rule third_checkv_quality_summary:
    output: os.path.join(RESULTS_DIR, "viruses", "third_checkv", "{assembly}_third_checkv", "complete_genomes.tsv"),
    input: os.path.join(RESULTS_DIR, "viruses", "third_checkv", "{assembly}_third_checkv", "completeness.tsv")
    conda: os.path.join(ENV_DIR, "cobra.yaml")
    log: os.path.join(RESULTS_DIR, "logs", "{assembly}_third_checkv_quality_summary.log")
    message: "Running the third CheckV per assembly - quality_summary"
    shell:
        """(date && python scripts/complete_genomes.py {input} {output} && date) &> {log}"""

# Extracting HQ (pro)viruses from third checkV
rule list_proviruses_checkv3:
    output: os.path.join(RESULTS_DIR, "viruses", "third_checkv", "{assembly}_third_checkv", "proviruses.txt")
    input: os.path.join(RESULTS_DIR, "viruses", "third_checkv", "{assembly}_third_checkv", "proviruses.fna")
    shell:
        """grep ">" {input} | sed 's/>//g' > {output} || touch {output}"""

rule list_HQ_checkv3:
    output:
        list_HQ = os.path.join(RESULTS_DIR, "viruses", "third_checkv", "{assembly}_third_checkv", "HQ_viruses.txt"),
        temp_proviruses = temp(os.path.join(RESULTS_DIR, "viruses", "third_checkv", "{assembly}_third_checkv", "temp_HQ_proviruses.txt")),
        list_HQ_proviruses = os.path.join(RESULTS_DIR, "viruses", "third_checkv", "{assembly}_third_checkv", "HQ_proviruses.txt"),
    input:
        quality = os.path.join(RESULTS_DIR, "viruses", "third_checkv", "{assembly}_third_checkv", "quality_summary.tsv"),
        proviruses = os.path.join(RESULTS_DIR, "viruses", "third_checkv", "{assembly}_third_checkv", "proviruses.txt"),
    message: "Extracting list of HQ (pro)viruses from third checkV"
    shell:
        """
        grep -q -E "No.*High" {input.quality} && grep -E "No.*High" {input.quality} | cut -f 1 > {output.list_HQ} || echo "" > {output.list_HQ};

        grep -q -E "Yes.*High" {input.quality} && grep -E "Yes.*High" {input.quality} | cut -f 1,2 > {output.temp_proviruses} || echo "No contigs" > {output.temp_proviruses}
        sed -i 's/\t/|.*\//g' {output.temp_proviruses}
        grep -q -E -f {output.temp_proviruses} {input.proviruses} && grep -E -f {output.temp_proviruses} "$(dirname {input.quality})/proviruses.txt" > {output.list_HQ_proviruses} || echo "" > {output.list_HQ_proviruses};
        """

rule seq_HQ_checkv3:
    output:
        fna_HQ = os.path.join(RESULTS_DIR, "viruses", "third_checkv", "{assembly}_third_checkv", "HQ_viruses.fna"),
        fna_HQ_proviruses = os.path.join(RESULTS_DIR, "viruses", "third_checkv", "{assembly}_third_checkv", "HQ_proviruses.fna"),
    input:
        quality = os.path.join(RESULTS_DIR, "viruses", "third_checkv", "{assembly}_third_checkv", "quality_summary.tsv"),
        list_HQ = os.path.join(RESULTS_DIR, "viruses", "third_checkv", "{assembly}_third_checkv", "HQ_viruses.txt"),
        list_HQ_proviruses = os.path.join(RESULTS_DIR, "viruses", "third_checkv", "{assembly}_third_checkv", "HQ_proviruses.txt"),

    conda: os.path.join(ENV_DIR, "viral_detection.yaml")
    message: "Extracting sequences of HQ (pro)viruses from third checkV"
    shell:
        """
        seqtk subseq "$(dirname {input.quality})/viruses.fna" {input.list_HQ} > {output.fna_HQ};
        sed -i 's/ /_/g' "$(dirname {input.quality})/proviruses.fna" && sed -i 's/ /_/g' {input.list_HQ_proviruses} &&
        seqtk subseq "$(dirname {input.quality})/proviruses.fna" {input.list_HQ_proviruses} > {output.fna_HQ_proviruses};
        """

rule regroup_HQ_checkv3:
    output:
        all_viruses = os.path.join(RESULTS_DIR, "viruses", "third_checkv", "all_HQ_viruses.fna"),
        all_proviruses = os.path.join(RESULTS_DIR, "viruses", "third_checkv", "all_HQ_proviruses.fna"),
    input:
        list_viruses = expand(os.path.join(RESULTS_DIR, "viruses", "third_checkv", "{assembly}_third_checkv", "HQ_viruses.fna"), assembly=SAMPLES_VIR),
        list_proviruses = expand(os.path.join(RESULTS_DIR, "viruses", "third_checkv", "{assembly}_third_checkv", "HQ_proviruses.fna"), assembly=SAMPLES_VIR),
    message: "Concatenating high-quality viruses and proviruses from third CheckV"
    shell:
        """
        cat {input.list_viruses} > {output.all_viruses}
        cat {input.list_proviruses} > {output.all_proviruses}
        """

# Constitution of final viral dataset
rule final_viral_dataset_vrhyme:
    output:
        viruses_with_duplicates = os.path.join(RESULTS_DIR, "viruses", "final_set_virus", "HQ_viruses_with_duplicates.fna"),
        viruses_no_duplicates = os.path.join(RESULTS_DIR, "viruses", "final_set_virus", "HQ_viruses_no_duplicates.fna"),
    input:
        viruses_checkv1 = os.path.join(RESULTS_DIR, "viruses", "first_checkv", "all_HQ_viruses.fna"),
        proviruses_checkv1 = os.path.join(RESULTS_DIR, "viruses", "first_checkv", "all_HQ_proviruses.fna"),
        viruses_checkv2 = os.path.join(RESULTS_DIR, "viruses", "second_checkv", "all_HQ_viruses.fna"),
        proviruses_checkv2 = os.path.join(RESULTS_DIR, "viruses", "second_checkv", "all_HQ_proviruses.fna"),
        viruses_checkv3 = os.path.join(RESULTS_DIR, "viruses", "third_checkv", "all_HQ_viruses.fna")
    conda: os.path.join(ENV_DIR, "viral_detection.yaml")
    message: "Establishing final list of viruses (not dereplicated yet) (without proviruses from binned viruses)"
    shell:
        """
        cat {input.viruses_checkv1} {input.proviruses_checkv1} {input.viruses_checkv2} {input.proviruses_checkv2} {input.viruses_checkv3} > {output.viruses_with_duplicates} &&
        seqkit rmdup -n {output.viruses_with_duplicates} > {output.viruses_no_duplicates}
        """

# Compiling final statistics of viral dataset constitution
rule summaries_vrhyme:
    output: 
	    bins = os.path.join(RESULTS_DIR, "statistics", "bins_vRhyme.csv"),
	    conts = os.path.join(RESULTS_DIR, "statistics", "contigs_vRhyme.csv"),
    input: expand(os.path.join(RESULTS_DIR, "viruses", "vrhyme", "{assembly}_vrhyme", "vRhyme_best_bins_fasta"), assembly=SAMPLES_VIR)
    message: "Computing statistics post vRhyme binning"
    shell:
        """
        echo "sample    bin     members proteins        redundancy" > {output.bins}
        echo "scaffold    bin" > {output.conts}
        for vrhyme_best_dir in {input}; do
            vrhyme_dir=$(dirname $vrhyme_best_dir)
            summary_file="$(echo $vrhyme_dir)/vRhyme_best_bins.*.summary.tsv"
            membership_file="$(echo $vrhyme_dir)/vRhyme_best_bins.*.membership.tsv"
            
            sample=$(basename $vrhyme_dir | sed 's/_vrhyme//')
            tail -n +2 $summary_file | sed "s/^/$sample /" >> {output.bins}
            tail -n +2 $membership_file >> {output.conts}
        done
        """

rule statistics_vrhyme:
    output: os.path.join(RESULTS_DIR, "statistics", "statistics_vRhyme.csv")
    input: expand(os.path.join(RESULTS_DIR, "viruses", "vrhyme", "{assembly}_vrhyme", "vRhyme_best_bins_fasta"), assembly=SAMPLES_VIR)
    message: "Computing statistics post vRhyme binning"
    shell:
        """
        echo "sample;#bins;#contigs_binned" > {output}
        for vrhyme_best_dir in {input}; do
            vrhyme_dir=$(dirname $vrhyme_best_dir)
            summary_file="$(echo $vrhyme_dir)/vRhyme_best_bins.*.summary.tsv"
	        membership_file="$(echo $vrhyme_dir)/vRhyme_best_bins.*.membership.tsv"

            bins=$(tail -n +2 $summary_file | wc -l | cut -d " " -f 1)
	        contigs_binned=$(tail -n +2 $membership_file | wc -l | cut -d " " -f 1) 
            echo "$(basename $vrhyme_dir);$bins;$contigs_binned"
        done >> {output}
        """

rule statistics_third_checkv:
    output: os.path.join(RESULTS_DIR, "statistics", "statistics_post_vRhyme.csv")
    input:
        vrhyme_list = expand(os.path.join(RESULTS_DIR, "viruses", "vrhyme", "{assembly}_vrhyme", "{assembly}_vRhyme_joined_bins.fasta"), assembly=SAMPLES_VIR),
        checkv_list = expand(os.path.join(RESULTS_DIR, "viruses", "third_checkv", "{assembly}_third_checkv", "quality_summary.tsv"), assembly=SAMPLES_VIR)
    params:
        assemblies = SAMPLES_VIR,
        results_dir = RESULTS_DIR,
    message: "Computing statistics of the second CheckV"
    shell:
        """
        echo "sample;#all_vrhyme;#proviruses_vrhyme;#complete_viruses_vrhyme;#complete_proviruses_vrhyme;#HQ_viruses_vrhyme;#HQ_proviruses_vrhyme" > {output}
        for ass in {params.assemblies}; do
            vrhyme="{params.results_dir}/viruses/vrhyme/$(echo $ass)_vrhyme/$(echo $ass)_vRhyme_joined_bins.fasta"
            checkv="{params.results_dir}/viruses/third_checkv/$(echo $ass)_third_checkv/quality_summary.tsv"

            n_vrhyme=$(grep -q ">" $vrhyme && grep ">" $vrhyme | wc -l || echo 0);
            n_vrhyme_proviruses=$(grep -q "_fragment" $vrhyme && grep "_fragment" $vrhyme | wc -l || echo 0);
            n_complete=$(grep -q "Complete" $checkv && grep "Complete" $checkv | wc -l || echo 0);
            n_complete_proviruses=$(grep -q -E "(_fragment|\|provirus)" $checkv && grep -E "(_fragment|\|provirus)" $checkv | grep -q "Complete" && grep "Complete" | wc -l || echo 0);
            n_high_quality=$(grep -q -P "High-quality\tHigh-quality" $checkv && grep -P "High-quality\tHigh-quality" $checkv | wc -l || echo 0);
            n_high_quality_proviruses=$(grep -q -E "(_fragment|\|provirus)" $checkv | grep -q -P "High-quality\tHigh-quality" && grep -P "High-quality\tHigh-quality" | wc -l || echo 0);
            echo "$ass;$n_vrhyme;$n_vrhyme_proviruses;$n_complete;$n_complete_proviruses;$n_high_quality;$n_high_quality_proviruses"
        done >> {output}
        """

rule statistics_final_viral_dataset:
    output: os.path.join(RESULTS_DIR, "statistics", "statistics_final_viral_dataset.csv")
    input:
        viruses_checkv1 = os.path.join(RESULTS_DIR, "viruses", "first_checkv", "all_HQ_viruses.fna"),
        proviruses_checkv1 = os.path.join(RESULTS_DIR, "viruses", "first_checkv", "all_HQ_proviruses.fna"),
        viruses_checkv2 = os.path.join(RESULTS_DIR, "viruses", "second_checkv", "all_HQ_viruses.fna"),
        proviruses_checkv2 = os.path.join(RESULTS_DIR, "viruses", "second_checkv", "all_HQ_proviruses.fna"),
        viruses_checkv3 = os.path.join(RESULTS_DIR, "viruses", "third_checkv", "all_HQ_viruses.fna"),
        proviruses_checkv3 = os.path.join(RESULTS_DIR, "viruses", "third_checkv", "all_HQ_proviruses.fna"),
        viruses_with_duplicates = os.path.join(RESULTS_DIR, "viruses", "final_set_virus", "HQ_viruses_with_duplicates.fna"),
        viruses_no_duplicates = os.path.join(RESULTS_DIR, "viruses", "final_set_virus", "HQ_viruses_no_duplicates.fna"),
    message: "Computing statistics of the third CheckV"
    shell:
        """
        quality1=$(dirname {input.viruses_checkv1})
        quality2=$(dirname {input.viruses_checkv2})
        quality3=$(dirname {input.viruses_checkv3})
        echo "#input_checkv1;#complete_checkv1;#all_HQ_checkv1;#input_checkv2;#complete_checkv2;#all_HQ_checkv2;#input_checkv3;#complete_checkv3;#all_HQ_checkv3;#total_checkv123;#total_nodup_checkv123" > {output}

        ncontigs1=$(find $quality1 -name "quality_summary.tsv" -exec tail -n +2 {{}} \; | wc -l);
        complete1=$(find $quality1 -name "quality_summary.tsv" -exec grep -c "Complete" {{}} \; | awk '{{sum+=$1}} END {{print sum}}');
        HQ1=$(find $quality1 -name "quality_summary.tsv" -exec grep -c "High-quality" {{}} \; | awk '{{sum+=$1}} END {{print sum}}');

        ncontigs2=$(find $quality2 -name "quality_summary.tsv" -exec tail -n +2 {{}} \; | wc -l);
        complete2=$(find $quality2 -name "quality_summary.tsv" -exec grep -c "Complete" {{}} \; | awk '{{sum+=$1}} END {{print sum}}');
        HQ2=$(find $quality2 -name "quality_summary.tsv" -exec grep -c "High-quality" {{}} \; | awk '{{sum+=$1}} END {{print sum}}');

        ncontigs3=$(find $quality3 -name "quality_summary.tsv" -exec tail -n +2 {{}} \; | wc -l);
        complete3=$(find $quality3 -name "quality_summary.tsv" -exec grep -c "Complete" {{}} \; | awk '{{sum+=$1}} END {{print sum}}');
        HQ3=$(find $quality3 -name "quality_summary.tsv" -exec grep -c "High-quality" {{}} \; | awk '{{sum+=$1}} END {{print sum}}');

        total123=$(grep ">" {input.viruses_with_duplicates} | wc -l);
        total123_dedup=$(grep ">" {input.viruses_no_duplicates} | wc -l);
        echo "$ncontigs1;$complete1;$HQ1;$ncontigs2;$complete2;$HQ2;$ncontigs3;$complete3;$HQ3;$total123;$total123_dedup" >> {output}
        """
