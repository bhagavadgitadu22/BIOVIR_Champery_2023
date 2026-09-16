# bakta annotation of each MAG
rule bakta_per_mag:
    input: 
        mag = os.path.join(RESULTS_DIR, "bins", "final_mag_dataset", "finalBins", "{mag}.fa"),
        db = config["bakta"]["database"]
    output: 
        ffn = os.path.join(RESULTS_DIR, "bins", "protein_annotation", "bakta", "bakta_{mag}", "{mag}.ffn"),
        faa = os.path.join(RESULTS_DIR, "bins", "protein_annotation", "bakta", "bakta_{mag}", "{mag}.faa"),
        gff3 = os.path.join(RESULTS_DIR, "bins", "protein_annotation", "bakta", "bakta_{mag}", "{mag}.gff3"),
    log: os.path.join(RESULTS_DIR, "logs", "bakta_{mag}.log")
    conda: os.path.join(ENV_DIR, "bakta.yaml")
    threads: config['bakta']['threads']
    message: "Running bakta on each MAG separately"
    shell:
        """(date && 
        bakta --threads {threads} --force --verbose --meta --keep-contig-headers \
            --db {input.db} --output $(dirname {output.faa}) --prefix {wildcards.mag} {input.mag} && 
        date) &> {log}"""

# defenseFinder on each MAG
rule defenseFinder_update:
    output: os.path.join(RESULTS_DIR, "logs", "defensefinder_update.txt")
    log: os.path.join(RESULTS_DIR, "logs", "defenseFinder_update.log")
    conda: os.path.join(ENV_DIR, "defensefinder.yaml")
    message: "Updating defenseFinder database"
    shell:
        """(date && defense-finder update && touch {output:q} && date) &> {log:q}"""

rule defenseFinder_per_mag:
    input: 
        bakta = os.path.join(RESULTS_DIR, "bins", "protein_annotation", "bakta", "bakta_{mag}", "{mag}.faa"),
        update = rules.defenseFinder_update.output
    output:
        systems=os.path.join(RESULTS_DIR, "bins", "protein_annotation", "defenseFinder", "defenseFinder_{mag}", "{mag}_defense_finder_systems.tsv"),
        genes=os.path.join(RESULTS_DIR, "bins", "protein_annotation", "defenseFinder", "defenseFinder_{mag}", "{mag}_defense_finder_genes.tsv")
    log: os.path.join(RESULTS_DIR, "logs", "defensefinder_{mag}.log")
    conda: os.path.join(ENV_DIR, "defensefinder.yaml")
    threads: config['defensefinder']['threads']
    message: "Running defenseFinder on each MAG separately"
    shell:
        """(date && defense-finder run -w {threads} --preserve-raw --antidefensefinder -o $(dirname {output.systems:q}) {input.bakta:q} && date) &> {log:q}"""

def outputs_defenseFinder_mags(wildcards, table):
    output_paths = [os.path.join(RESULTS_DIR, "bins", "protein_annotation", "defenseFinder", f"defenseFinder_{i}", f"{i}_defense_finder_{table}.tsv") for i in representative_mag_ids()]
    return output_paths

def outputs_defenseFinder_mag_systems(wildcards):
    return outputs_defenseFinder_mags(wildcards, "systems")

def outputs_defenseFinder_mag_genes(wildcards):
    return outputs_defenseFinder_mags(wildcards, "genes")

rule defenseFinder_all_mags:
    input:
        systems=outputs_defenseFinder_mag_systems,
        genes=outputs_defenseFinder_mag_genes
    output:
        systems=os.path.join(RESULTS_DIR, "bins", "protein_annotation", "defenseFinder", "all_MAGs_defenseFinder_systems.tsv"),
        genes=os.path.join(RESULTS_DIR, "bins", "protein_annotation", "defenseFinder", "all_MAGs_defenseFinder_genes.tsv")
    log: os.path.join(RESULTS_DIR, "logs", "defenseFinder_mags.log")
    message: "Global defenseFinder for MAGs"
    shell:
        """(date && 
        awk 'FNR == 1 && NR != 1 {{next}} {{print}}' {input.systems} > {output.systems:q} &&
        awk 'FNR == 1 && NR != 1 {{next}} {{print}}' {input.genes} > {output.genes:q} &&
        date) &> {log}"""

# preparing theBIGbam annotation file
def outputs_bakta_mags(wildcards):
    output_paths = [os.path.join(RESULTS_DIR, "bins", "protein_annotation", "bakta", f"bakta_{i}", f"{i}.gff3") for i in representative_mag_ids()]
    return output_paths

rule copy_bakta_gff:
    input: outputs_bakta_mags
    output: directory(os.path.join(RESULTS_DIR, "bins", "protein_annotation", "bakta", "all_MAGs_bakta"))
    log: os.path.join(RESULTS_DIR, "logs", "copy_bakta_gff.log")
    message: "Copying all bakta gff3 files to a single directory"
    shell:
        """(date && 
        mkdir -p {output:q} &&
        for f in {input}; do 
            cp $f {output:q}/
        done && 
        date) &> {log}"""

# Reformat the gene-level DefenseFinder output for feature matching.
rule reformat_defence_results:
    input: rules.defenseFinder_all_mags.output.genes
    output: os.path.join(RESULTS_DIR, "bins", "protein_annotation", "defenseFinder", "all_MAGs_defenseFinder_reformatted.csv")
    log: os.path.join(RESULTS_DIR, "logs", "reformat_defensefinder_mags.log")
    params:
        converter=srcdir("../../scripts/reformat_feature_annotations.py")
    shell:
        """(date &&
        python {params.converter:q} --input {input:q} --id-column hit_id --output {output:q} &&
        date) 2>&1 | tee {log:q}"""

rule combine_mag_annotations:
    input:
        bakta = rules.copy_bakta_gff.output,
        defenseFinder = rules.reformat_defence_results.output
    output: os.path.join(RESULTS_DIR, "bins", "protein_annotation", "annotations_on_mags_enriched")
    conda: os.path.join(ENV_DIR, "thebigbam.yaml")
    log: os.path.join(RESULTS_DIR, "logs", "combine_mag_annotations.log")
    shell:
        """(date && 
        thebigbam add-contig-annotations -g {input.bakta} --csv {input.defenseFinder} \
            --match-by feature_type,locus_tag --prefix defensefinder_ --keep-multiple -o {output} &&
        date) &> {log}"""
