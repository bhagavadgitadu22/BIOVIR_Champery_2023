# Dereplication of the viruses
rule blast_before_dereplication:
    output: 
        blast_db = temp(directory(os.path.join(RESULTS_DIR, "final_set_virus", "HQ_viruses_no_duplicates"))),
        blast_results = os.path.join(RESULTS_DIR, "final_set_virus", "blastn_not_derep_viruses_vs_all.tsv"),
    input:
        fna_viruses_not_derep = os.path.join(RESULTS_DIR, "final_set_virus", "HQ_viruses_no_duplicates.fna")
    conda: os.path.join(ENV_DIR, "dereplication.yaml")
    threads: config['blast']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "blast_all_vs_all_viruses.log")
    message: "BLAST all-vs-all of the viruses"
    shell:
        """
        (date && makeblastdb -in {input.fna_viruses_not_derep} -dbtype nucl -out {output.blast_db} &&
        blastn -num_threads {threads} -query {input.fna_viruses_not_derep} -db {output.blast_db} -outfmt '6 std qlen slen' -max_target_seqs 10000 -out {output.blast_results} &&
        date) &> {log}
        """

rule dereplication:
    output: 
        ani_results = os.path.join(RESULTS_DIR, "final_set_virus", "ani_not_derep_viruses_vs_all.tsv"),
        clustering_results = os.path.join(RESULTS_DIR, "final_set_virus", "clusters_not_derep_viruses.tsv"),
        list_viruses_derep = os.path.join(RESULTS_DIR, "final_set_virus", "HQ_viruses_dereplicated.txt"),
        fna_viruses_derep = os.path.join(RESULTS_DIR, "final_set_virus", "HQ_viruses_dereplicated.fna"),
    input:
        blast_results = os.path.join(RESULTS_DIR, "final_set_virus", "blastn_not_derep_viruses_vs_all.tsv"), 
        fna_viruses_not_derep = os.path.join(RESULTS_DIR, "final_set_virus", "HQ_viruses_no_duplicates.fna"),
    conda: os.path.join(ENV_DIR, "dereplication.yaml")
    log: os.path.join(RESULTS_DIR, "logs", "dereplication_viruses.log")
    message: "Dereplication of the viral dataset"
    shell:
        """
        (date && python scripts/ani_calc.py -i {input.blast_results} -o {output.ani_results} &&
        python scripts/ani_clust.py --fna {input.fna_viruses_not_derep} --ani {output.ani_results} --out {output.clustering_results} --min_ani 95 --min_tcov 85 --min_qcov 0 &&
        cut -f 1 {output.clustering_results} > {output.list_viruses_derep} &&
        seqtk subseq {input.fna_viruses_not_derep} {output.list_viruses_derep} > {fna.list_viruses_derep} && date) &> {log}
        """

# Checking similarities between viruses kept in case for instance some viruses are included in others
rule blast_dereplicated_viruses:
    output: 
        blast_db = temp(directory(os.path.join(RESULTS_DIR, "final_set_virus", "HQ_viruses_dereplicated"))),
        blast_results = os.path.join(RESULTS_DIR, "final_set_virus", "blastn_dereplicated_viruses_vs_all.tsv"),
        ani_results = os.path.join(RESULTS_DIR, "final_set_virus", "ani_dereplicated_viruses_vs_all.tsv"),
    input: 
        fna_viruses_derep = os.path.join(RESULTS_DIR, "final_set_virus", "HQ_viruses_dereplicated.fna")
    conda: os.path.join(ENV_DIR, "dereplication.yaml")
    threads: config['blast']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "blast_dereplicated_viruses.log")
    message: "Checking similarities of dereplicated viruses"
    shell:
        """
        (date && makeblastdb -in {input} -dbtype nucl -out {output.blast_db} &&
        blastn -num_threads {threads} -query {input.fna_viruses_derep} -db {output.blast_db} -outfmt '6 std qlen slen' -max_target_seqs 10000 -out {output.blast_results} &&
        python scripts/ani_calc.py -i {output.blast_results} -o {output.ani_results} && date) > {log}
        """
