# Processing first CheckV results
# Extracting list of proviruses from checkV (not only HQ)
rule list_proviruses_checkv:
    output: 
        orig = os.path.join(RESULTS_DIR, "viruses", "{number}_checkv", "{assembly}_{number}_checkv", "proviruses.txt")
    input: 
        orig = os.path.join(RESULTS_DIR, "viruses", "{number}_checkv", "{assembly}_{number}_checkv", "proviruses.fna")
    shell:
        """grep ">" {input.orig} | sed 's/>//g' > {output.orig} || touch {output.orig}"""

# Extracting lists of HQ viruses and proviruses from checkV
rule list_HQ_checkv:
    output:
        list_HQ = os.path.join(RESULTS_DIR, "viruses", "{number}_checkv", "{assembly}_{number}_checkv", "HQ_viruses.txt"),
        temp_proviruses = temp(os.path.join(RESULTS_DIR, "viruses", "{number}_checkv", "{assembly}_{number}_checkv", "temp_HQ_proviruses.txt")),
        list_HQ_proviruses = os.path.join(RESULTS_DIR, "viruses", "{number}_checkv", "{assembly}_{number}_checkv", "HQ_proviruses.txt"),
    input:
        quality = os.path.join(RESULTS_DIR, "viruses", "{number}_checkv", "{assembly}_{number}_checkv", "quality_summary.tsv"),
        proviruses = os.path.join(RESULTS_DIR, "viruses", "{number}_checkv", "{assembly}_{number}_checkv", "proviruses.txt"),
    message: "Extracting list of HQ (pro)viruses from checkV"
    shell:
        """
        grep -q -E "No.*High" {input.quality} && grep -E "No.*High" {input.quality} | cut -f 1 > {output.list_HQ} || echo "" > {output.list_HQ};
        
        grep -q -E "Yes.*High" {input.quality} && grep -E "Yes.*High" {input.quality} | cut -f 1,2 > {output.temp_proviruses} || echo "No contigs" > {output.temp_proviruses}
        sed -i 's/\t/|.*\//g' {output.temp_proviruses}
        grep -q -E -f {output.temp_proviruses} {input.proviruses} && grep -E -f {output.temp_proviruses} "$(dirname {input.quality})/proviruses.txt" > {output.list_HQ_proviruses} || echo "" > {output.list_HQ_proviruses};
        """

# Extract contigs >= 5kb with at least one viral gene according to checkV
rule list_viral_contigs_checkv:
    output:
        list_all = os.path.join(RESULTS_DIR, "viruses", "{number}_checkv", "{assembly}_{number}_checkv", "all_viruses.txt"),
        list_all_proviruses = os.path.join(RESULTS_DIR, "viruses", "{number}_checkv", "{assembly}_{number}_checkv", "all_proviruses.txt"),
    input:
        quality = os.path.join(RESULTS_DIR, "viruses", "{number}_checkv", "{assembly}_{number}_checkv", "quality_summary.tsv"),
        proviruses = os.path.join(RESULTS_DIR, "viruses", "{number}_checkv", "{assembly}_{number}_checkv", "proviruses.txt"),
    message: "Extracting list of (pro)viruses from first and second checkV"
    shell:
        """
        awk '$1>=2' {input.quality} | awk '$2>=5000' | awk '$3=="No"' | cut -f 1 > {output.list_all};
        awk '$1>=2' {input.quality} | awk '$2>=5000' | awk '$3=="Yes"' | cut -f 1 > {output.list_all_proviruses};
#        awk '$1>=2' {input.quality} | awk '$3=="No"' | cut -f 1 > {output.list_all};
#        awk '$1>=2' {input.quality} | awk '$3=="Yes"' | cut -f 1 > {output.list_all_proviruses};
        """

rule seq_viruses_checkv:
    output:
        fna_HQ = os.path.join(RESULTS_DIR, "viruses", "{number}_checkv", "{assembly}_{number}_checkv", "{completeness}_viruses.fna"),
        fna_HQ_proviruses = os.path.join(RESULTS_DIR, "viruses", "{number}_checkv", "{assembly}_{number}_checkv", "{completeness}_proviruses.fna"),
    input:
        quality = os.path.join(RESULTS_DIR, "viruses", "{number}_checkv", "{assembly}_{number}_checkv", "quality_summary.tsv"),
        list_HQ = os.path.join(RESULTS_DIR, "viruses", "{number}_checkv", "{assembly}_{number}_checkv", "{completeness}_viruses.txt"),
        list_HQ_proviruses = os.path.join(RESULTS_DIR, "viruses", "{number}_checkv", "{assembly}_{number}_checkv", "{completeness}_proviruses.txt")
    conda: os.path.join(ENV_DIR, "viral_detection.yaml")
    message: "Extracting sequences of (pro)viruses from checkV"
    shell:
        """
        seqtk subseq "$(dirname {input.quality})/viruses.fna" {input.list_HQ} > {output.fna_HQ};

        sed -i 's/ /_/g' "$(dirname {input.quality})/proviruses.fna" && sed -i 's/ /_/g' {input.list_HQ_proviruses} &&
        seqtk subseq "$(dirname {input.quality})/proviruses.fna" {input.list_HQ_proviruses} > {output.fna_HQ_proviruses};
        """

# Concatenating HQ viruses and proviruses from CheckV, both for all and only HQ viruses
rule regroup_viruses_checkv:
    output:
        all_viruses = os.path.join(RESULTS_DIR, "viruses", "{number}_checkv", "all_{completeness}_viruses.fna"),
        all_proviruses = os.path.join(RESULTS_DIR, "viruses", "{number}_checkv", "all_{completeness}_proviruses.fna"),
    input:
        list_viruses = expand(os.path.join(RESULTS_DIR, "viruses", "{{number}}_checkv", "{assembly}_{{number}}_checkv", "{{completeness}}_viruses.fna"), assembly=SAMPLES_VIR),
        list_proviruses = expand(os.path.join(RESULTS_DIR, "viruses", "{{number}}_checkv", "{assembly}_{{number}}_checkv", "{{completeness}}_proviruses.fna"), assembly=SAMPLES_VIR),
    message: "Concatenating viruses and proviruses from CheckV"
    shell:
        """
        cat {input.list_viruses} > {output.all_viruses}
        cat {input.list_proviruses} > {output.all_proviruses}
        """

# Removal of complete viruses and proviruses from viral contigs for COBRA
rule prep_cobra:
    output:
        list_cobra = os.path.join(RESULTS_DIR, "viruses", "prep_cobra", "{assembly}_for_COBRA.txt"),
        fna_cobra = os.path.join(RESULTS_DIR, "viruses", "prep_cobra", "{assembly}_for_COBRA.fna"),
    input: 
        quality = os.path.join(RESULTS_DIR, "viruses", "first_checkv", "{assembly}_first_checkv", "quality_summary.tsv"),
        fna = rules.combine_vibrant_and_genomad.output.combined_viruses,
    conda: os.path.join(ENV_DIR, "viral_detection.yaml")
    message: "Preparing COBRA input contigs"
    shell:
        """
        grep -v "_fragment" {input.quality} | grep -v "provirus" | grep -v "Complete" | tail +2 | cut -f 1 > {output.list_cobra} && 
        seqtk subseq {input.fna} {output.list_cobra} > {output.fna_cobra}
        """

# Statistics of viruses obtained with first CheckV
rule statistics_first_checkv:
    output: os.path.join(RESULTS_DIR, "statistics", "statistics_post_VIBRANT.csv")
    input:
        vibrant_list = expand(os.path.join(RESULTS_DIR, "viruses", "vibrant", "VIBRANT_{assembly}.filtered2000.renamed.contigs", "VIBRANT_phages_{assembly}.filtered2000.renamed.contigs", "{assembly}.filtered2000.renamed.contigs.phages_combined.fna"), assembly=SAMPLES_VIR),
        genomad_list = expand(os.path.join(RESULTS_DIR, "viruses", "genomad", "geNomad_{assembly}.filtered2000.renamed.contigs", "{assembly}.filtered2000.renamed.contigs_summary", "{assembly}.filtered2000.renamed.contigs_virus.fna"), assembly=SAMPLES_VIR),
        combined_list = expand(os.path.join(RESULTS_DIR, "viruses", "combined_viruses_for_first_checkv", "combined_viruses_{assembly}.fna"), assembly=SAMPLES_VIR),
        checkv_list = expand(os.path.join(RESULTS_DIR, "viruses", "first_checkv", "{assembly}_first_checkv", "quality_summary.tsv"), assembly=SAMPLES_VIR),
        cobra_list = expand(os.path.join(RESULTS_DIR, "viruses", "prep_cobra", "{assembly}_for_COBRA.fna"), assembly=SAMPLES_VIR),
    params: 
        assemblies = SAMPLES_VIR,
        results_dir = RESULTS_DIR,
    message: "Computing statistics of the first CheckV"
    shell:
        """
        echo "sample;#all_vibrant;#proviruses_vibrant;#complete_viruses_vibrant;#complete_proviruses_vibrant;#HQ_viruses_vibrant;#HQ_proviruses_vibrant;#contigs_for_COBRA" > {output}
        for ass in {params.assemblies}; do
            vibrant="{params.results_dir}/viruses/vibrant/VIBRANT_$(echo $ass).filtered2000.renamed.contigs/VIBRANT_phages_$(echo $ass).filtered2000.renamed.contigs/$(echo $ass).filtered2000.renamed.contigs.phages_combined.fna"
            genomad="{params.results_dir}/viruses/genomad/geNomad_$(echo $ass).filtered2000.renamed.contigs/$(echo $ass).filtered2000.renamed.contigs_summary/$(echo $ass).filtered2000.renamed.contigs_virus.fna"
            combined="{params.results_dir}/viruses/combined_viruses_for_first_checkv/combined_viruses_$(echo $ass).fna"
            
            checkv="{params.results_dir}/viruses/first_checkv/$(echo $ass)_first_checkv/quality_summary.tsv"
            cobra="{params.results_dir}/viruses/prep_cobra/$(echo $ass)_for_COBRA.fna"

            n_vibrant=$(grep -q ">" $vibrant && grep ">" $vibrant | wc -l || echo 0);
            n_vibrant_proviruses=$(grep -q "_fragment" $vibrant && grep "_fragment" $vibrant | wc -l || echo 0); 
            n_genomad=$(grep -q ">" $genomad && grep ">" $genomad | wc -l || echo 0);
            n_genomad_proviruses=$(grep -q "provirus" $genomad && grep "provirus" $genomad | wc -l || echo 0); 
            n_combined=$(grep -q ">" $combined && grep ">" $combined | wc -l || echo 0);

            n_complete=$(grep -q "Complete" $checkv && grep "Complete" $checkv | wc -l || echo 0);
            n_complete_proviruses=$(grep -q -E "(_fragment|\|provirus)" $checkv && grep -E "(_fragment|\|provirus)" $checkv | grep -q "Complete" && grep "Complete" | wc -l || echo 0);
            n_high_quality=$(grep -q -P "High-quality\tHigh-quality" $checkv && grep -P "High-quality\tHigh-quality" $checkv | wc -l || echo 0);
            n_high_quality_proviruses=$(grep -q -E "(_fragment|\|provirus)" $checkv | grep -q -P "High-quality\tHigh-quality" && grep -P "High-quality\tHigh-quality" | wc -l || echo 0); 
            ncobra=$(grep -q ">" $cobra && grep ">" $cobra | wc -l || echo 0); 
            echo "$ass;$n_vibrant;$n_vibrant_proviruses;$n_genomad;$n_genomad_proviruses;$combined;$n_complete;$n_complete_proviruses;$n_high_quality;$n_high_quality_proviruses;$ncobra"
        done >> {output}
        """
