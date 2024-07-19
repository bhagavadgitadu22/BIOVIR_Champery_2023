# Merge COBRA results for a CheckV quality check
rule concat_viruses_cobra:
    output: os.path.join(RESULTS_DIR, "viruses", "cobra", "{assembly}_viruses_post_cobra.fna")
    input: os.path.join(RESULTS_DIR, "viruses", "cobra", "{assembly}_cobra", "COBRA_joining_summary.txt")
    shell:
        """
        dir=$(dirname {input})
        cat $dir/COBRA_category_i_self_circular.fasta > {output}
        cat $dir/COBRA_category_ii-a_extended_circular_unique.fasta >> {output}
        cat $dir/COBRA_category_ii-b_extended_partial_unique.fasta >> {output}
        cat $dir/COBRA_category_ii-c_extended_failed.fasta >> {output}
        cat $dir/COBRA_category_iii_orphan_end.fasta >> {output}
        """

rule second_checkv:
    output:
        checkv_quality = os.path.join(RESULTS_DIR, "viruses", "second_checkv", "{assembly}_second_checkv", "quality_summary.tsv"),
        checkv_proviruses = os.path.join(RESULTS_DIR, "viruses", "second_checkv", "{assembly}_second_checkv", "proviruses.fna"),
    input:
        cobra = os.path.join(RESULTS_DIR, "viruses", "cobra", "{assembly}_viruses_post_cobra.fna"),
        db = rules.db_checkv.output,
    conda: os.path.join(ENV_DIR, "viral_detection.yaml")
    threads: config['checkv']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "{assembly}_second_checkv.log")
    message: "Running the second CheckV per assembly"
    shell:
        """(date && checkv end_to_end -t {threads} -d $(dirname $(dirname {input.db})) {input.cobra} $(dirname {output.checkv_quality}) && date) &> {log}"""

# Extracting HQ (pro)viruses from second checkV
rule list_proviruses_checkv2:
    output: os.path.join(RESULTS_DIR, "viruses", "second_checkv", "{assembly}_second_checkv", "proviruses.txt")
    input: os.path.join(RESULTS_DIR, "viruses", "second_checkv", "{assembly}_second_checkv", "proviruses.fna")
    shell:
        """grep ">" {input} | sed 's/>//g' > {output} || touch {output}"""

rule list_HQ_checkv2:
    output:
        list_HQ = os.path.join(RESULTS_DIR, "viruses", "second_checkv", "{assembly}_second_checkv", "HQ_viruses.txt"),
        temp_proviruses = temp(os.path.join(RESULTS_DIR, "viruses", "second_checkv", "{assembly}_second_checkv", "temp_HQ_proviruses.txt")),
        list_HQ_proviruses = os.path.join(RESULTS_DIR, "viruses", "second_checkv", "{assembly}_second_checkv", "HQ_proviruses.txt"),
    input:
        quality = os.path.join(RESULTS_DIR, "viruses", "second_checkv", "{assembly}_second_checkv", "quality_summary.tsv"),
        proviruses = os.path.join(RESULTS_DIR, "viruses", "second_checkv", "{assembly}_second_checkv", "proviruses.txt"),
    message: "Extracting list of HQ (pro)viruses from second checkV"
    shell:
        """
        grep -q -E "No.*High" {input.quality} && grep -E "No.*High" {input.quality} | cut -f 1 > {output.list_HQ} || echo "" > {output.list_HQ};

        grep -q -E "Yes.*High" {input.quality} && grep -E "Yes.*High" {input.quality} | cut -f 1,2 > {output.temp_proviruses} || echo "No contigs" > {output.temp_proviruses}
        sed -i 's/\t/|.*\//g' {output.temp_proviruses}
        grep -q -E -f {output.temp_proviruses} {input.proviruses} && grep -E -f {output.temp_proviruses} "$(dirname {input.quality})/proviruses.txt" > {output.list_HQ_proviruses} || echo "" > {output.list_HQ_proviruses};
        """

rule seq_HQ_checkv2:
    output:
        fna_HQ = os.path.join(RESULTS_DIR, "viruses", "second_checkv", "{assembly}_second_checkv", "HQ_viruses.fna"),
        fna_HQ_proviruses = os.path.join(RESULTS_DIR, "viruses", "second_checkv", "{assembly}_second_checkv", "HQ_proviruses.fna"),
    input:
        quality = os.path.join(RESULTS_DIR, "viruses", "second_checkv", "{assembly}_second_checkv", "quality_summary.tsv"),
        list_HQ = os.path.join(RESULTS_DIR, "viruses", "second_checkv", "{assembly}_second_checkv", "HQ_viruses.txt"),
        list_HQ_proviruses = os.path.join(RESULTS_DIR, "viruses", "second_checkv", "{assembly}_second_checkv", "HQ_proviruses.txt"),
        
    conda: os.path.join(ENV_DIR, "viral_detection.yaml")
    message: "Extracting sequences of HQ (pro)viruses from second checkV"
    shell:
        """
        seqtk subseq "$(dirname {input.quality})/viruses.fna" {input.list_HQ} > {output.fna_HQ};
        sed -i 's/ /_/g' "$(dirname {input.quality})/proviruses.fna" && sed -i 's/ /_/g' {input.list_HQ_proviruses} &&
        seqtk subseq "$(dirname {input.quality})/proviruses.fna" {input.list_HQ_proviruses} > {output.fna_HQ_proviruses};
        """

rule regroup_HQ_checkv2:
    output:
        all_viruses = os.path.join(RESULTS_DIR, "viruses", "second_checkv", "all_HQ_viruses.fna"),
        all_proviruses = os.path.join(RESULTS_DIR, "viruses", "second_checkv", "all_HQ_proviruses.fna"),
    input:
        list_viruses = expand(os.path.join(RESULTS_DIR, "viruses", "second_checkv", "{assembly}_second_checkv", "HQ_viruses.fna"), assembly=SAMPLES_VIR),
        list_proviruses = expand(os.path.join(RESULTS_DIR, "viruses", "second_checkv", "{assembly}_second_checkv", "HQ_proviruses.fna"), assembly=SAMPLES_VIR),
    message: "Concatenating high-quality viruses and proviruses from second CheckV"
    shell:
        """
        cat {input.list_viruses} > {output.all_viruses}
        cat {input.list_proviruses} > {output.all_proviruses}
        """

# Removal of complete viruses and proviruses from COBRA results for vRhyme
rule prep_vrhyme:
    output:
        list_vrhyme = os.path.join(RESULTS_DIR, "viruses", "prep_vrhyme", "{assembly}_for_vRhyme.txt"),
        fna_vrhyme = os.path.join(RESULTS_DIR, "viruses", "prep_vrhyme", "{assembly}_for_vRhyme.fna"),
    input:
        quality = os.path.join(RESULTS_DIR, "viruses", "second_checkv", "{assembly}_second_checkv", "quality_summary.tsv"),
        fna = os.path.join(RESULTS_DIR, "viruses", "cobra", "{assembly}_viruses_post_cobra.fna"),
    conda: os.path.join(ENV_DIR, "viral_detection.yaml")
    message: "Preparing vRhyme input contigs"
    shell:
        """
        grep -v "_fragment" {input.quality} | grep -v "High-quality" | tail +2 | cut -f 1 > {output.list_vrhyme} &&
        seqtk subseq {input.fna} {output.list_vrhyme} > {output.fna_vrhyme}
        """

# Statistics of viruses obtained with second CheckV
rule statistics_second_checkv:
    output: os.path.join(RESULTS_DIR, "statistics", "statistics_post_COBRA.csv")
    input:
        vibrant_list = expand(os.path.join(RESULTS_DIR, "viruses", "vibrant", "VIBRANT_{assembly}.renamed.contigs", "VIBRANT_phages_{assembly}.renamed.contigs", "{assembly}.renamed.contigs.phages_combined.fna"), assembly=SAMPLES_VIR),
        cobra_list = expand(os.path.join(RESULTS_DIR, "viruses", "cobra", "{assembly}_viruses_post_cobra.fna"), assembly=SAMPLES_VIR),
        checkv_list = expand(os.path.join(RESULTS_DIR, "viruses", "second_checkv", "{assembly}_second_checkv", "quality_summary.tsv"), assembly=SAMPLES_VIR),
        vrhyme_list = expand(os.path.join(RESULTS_DIR, "viruses", "prep_vrhyme", "{assembly}_for_vRhyme.fna"), assembly=SAMPLES_VIR),
    params:
        assemblies = SAMPLES_VIR,
        results_dir = RESULTS_DIR,
    message: "Computing statistics of the second CheckV"
    shell:
        """
        echo "sample;#all_vibrant;#all_cobra;#proviruses_cobra;#complete_viruses_cobra;#complete_proviruses_cobra;#HQ_viruses_cobra;#HQ_proviruses_cobra;#contigs_for_vrhyme" > {output}
        for ass in {params.assemblies}; do
            vibrant="{params.results_dir}/viruses/vibrant/VIBRANT_$(echo $ass).renamed.contigs/VIBRANT_phages_$(echo $ass).renamed.contigs/$(echo $ass).renamed.contigs.phages_combined.fna"
            cobra="{params.results_dir}/viruses/cobra/$(echo $ass)_viruses_post_cobra.fna"
            checkv="{params.results_dir}/viruses/second_checkv/$(echo $ass)_second_checkv/quality_summary.tsv"
            vrhyme="{params.results_dir}/viruses/prep_vrhyme/$(echo $ass)_for_vRhyme.fna"

            n_vibrant=$(grep -q ">" $vibrant && grep ">" $vibrant | wc -l || echo 0);
            n_cobra=$(grep -q ">" $cobra && grep ">" $cobra | wc -l || echo 0);
            n_cobra_proviruses=$(grep -q "_fragment" $cobra && grep "_fragment" $cobra | wc -l || echo 0);
            n_complete=$(grep -q "Complete" $checkv && grep "Complete" $checkv | wc -l || echo 0);
            n_complete_proviruses=$(grep -q -E "(_fragment|\|provirus)" $checkv && grep -E "(_fragment|\|provirus)" $checkv | grep -q "Complete" && grep "Complete" | wc -l || echo 0);
            n_high_quality=$(grep -q -P "High-quality\tHigh-quality" $checkv && grep -P "High-quality\tHigh-quality" $checkv | wc -l || echo 0);
            n_high_quality_proviruses=$(grep -q -E "(_fragment|\|provirus)" $checkv | grep -q -P "High-quality\tHigh-quality" && grep -P "High-quality\tHigh-quality" | wc -l || echo 0);
            nvrhyme=$(grep -q ">" $vrhyme && grep ">" $vrhyme | wc -l || echo 0);
            echo "$ass;$n_vibrant;$n_cobra;$n_cobra_proviruses;$n_complete;$n_complete_proviruses;$n_high_quality;$n_high_quality_proviruses;$nvrhyme"
        done >> {output}
        """
