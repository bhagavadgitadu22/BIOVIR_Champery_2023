# Checking similarities between viruses kept in case for instance some viruses are included in others
rule blast_dereplicated_viruses:
    output:
        blast_results = os.path.join(RESULTS_DIR, "viruses", "final_set_virus", "blastn_dereplicated_viruses_vs_all.tsv"),
    input: 
        fna_viruses_derep = rules.viruses_dereplicated.output.fna_viruses_derep
    conda: os.path.join(ENV_DIR, "dereplication.yaml")
    threads: config['blast']['threads']
    log: os.path.join(RESULTS_DIR, "logs", "blast_between_dereplicated_viruses.log")
    message: "Checking similarities of dereplicated viruses"
    shell:
        """(date && blastn -num_threads {threads} -query {input.fna_viruses_derep} -subject {input.fna_viruses_derep} -outfmt '6 std qlen slen' -max_target_seqs 10000 -out {output.blast_results} && date) > {log}"""
