# Domain-specific gene prediction followed by shared eggNOG functional annotation.
rule prodigal_per_mag:
    input:
        fasta=lambda wc: analysis_mag_inventory()[wc.mag]["FASTA"]
    output:
        faa=os.path.join(RESULTS_DIR, "bins", "protein_annotation", "prodigal", "{mag}", "{mag}.faa"),
        ffn=os.path.join(RESULTS_DIR, "bins", "protein_annotation", "prodigal", "{mag}", "{mag}.ffn"),
        gff=os.path.join(RESULTS_DIR, "bins", "protein_annotation", "prodigal", "{mag}", "{mag}.gff")
    conda: os.path.join(ENV_DIR, "prodigal.yaml")
    log: os.path.join(RESULTS_DIR, "logs", "prodigal_{mag}.log")
    shell:
        """prodigal -i {input.fasta:q} -p meta -f gff -a {output.faa:q} \
            -d {output.ffn:q} -o {output.gff:q} > {log:q} 2>&1"""

rule metaeuk_per_mag:
    input:
        fasta=lambda wc: analysis_mag_inventory()[wc.mag]["FASTA"],
        database=config["metaeuk"]["database"]
    output:
        faa=os.path.join(RESULTS_DIR, "bins", "protein_annotation", "metaeuk", "{mag}", "{mag}.fas"),
        ffn=os.path.join(RESULTS_DIR, "bins", "protein_annotation", "metaeuk", "{mag}", "{mag}.codon.fas"),
        gff=os.path.join(RESULTS_DIR, "bins", "protein_annotation", "metaeuk", "{mag}", "{mag}.gff")
    params:
        prefix=lambda wc, output: os.path.splitext(output.faa)[0],
        tmp=os.path.join(RESULTS_DIR, "bins", "protein_annotation", "metaeuk", "{mag}", "tmp")
    threads: config["metaeuk"]["threads"]
    conda: os.path.join(ENV_DIR, "metaeuk.yaml")
    log: os.path.join(RESULTS_DIR, "logs", "metaeuk_{mag}.log")
    shell:
        """metaeuk easy-predict {input.fasta:q} {input.database:q} {params.prefix:q} \
            {params.tmp:q} --threads {threads} --remove-tmp-files 1 > {log:q} 2>&1"""

def predicted_mag_genes(wildcards, extension):
    eukaryotic = analysis_mag_inventory()[wildcards.mag]["Genome_type"] == "eukaryotic"
    outputs = rules.metaeuk_per_mag.output if eukaryotic else rules.prodigal_per_mag.output
    return expand(getattr(outputs, extension), mag=wildcards.mag)[0]

rule prepare_mag_genes:
    input:
        fasta=lambda wc: analysis_mag_inventory()[wc.mag]["FASTA"],
        faa=lambda wc: predicted_mag_genes(wc, "faa"),
        ffn=lambda wc: predicted_mag_genes(wc, "ffn"),
        gff=lambda wc: predicted_mag_genes(wc, "gff")
    output:
        faa=os.path.join(RESULTS_DIR, "bins", "protein_annotation", "genes", "{mag}", "{mag}.faa"),
        ffn=os.path.join(RESULTS_DIR, "bins", "protein_annotation", "genes", "{mag}", "{mag}.ffn"),
        gff=os.path.join(RESULTS_DIR, "bins", "protein_annotation", "genes", "{mag}", "{mag}.gff3")
    params:
        genome_type=lambda wc: analysis_mag_inventory()[wc.mag]["Genome_type"]
    log: os.path.join(RESULTS_DIR, "logs", "prepare_genes_{mag}.log")
    shell:
        """python scripts/prepare_mag_genes.py --mag {wildcards.mag:q} --genome-type {params.genome_type:q} \
            --fasta {input.fasta:q} --faa {input.faa:q} --ffn {input.ffn:q} --gff {input.gff:q} \
            --output-faa {output.faa:q} --output-ffn {output.ffn:q} --output-gff {output.gff:q} > {log:q} 2>&1"""

rule eggnog_mapper_per_mag:
    input:
        faa=rules.prepare_mag_genes.output.faa,
        database=config["eggnog_mapper"]["database"]
    output:
        annotations=os.path.join(RESULTS_DIR, "bins", "protein_annotation", "eggnog", "{mag}", "{mag}.emapper.annotations")
    params:
        outdir=lambda wc, output: os.path.dirname(output.annotations)
    threads: config["eggnog_mapper"]["threads"]
    conda: os.path.join(ENV_DIR, "eggnog_mapper.yaml")
    log: os.path.join(RESULTS_DIR, "logs", "eggnog_{mag}.log")
    shell:
        """emapper.py --itype proteins -i {input.faa:q} --data_dir {input.database:q} \
            -m diamond --cpu {threads} --output {wildcards.mag:q} --output_dir {params.outdir:q} \
            --override > {log:q} 2>&1"""

rule annotate_mag_gff:
    input:
        gff=rules.prepare_mag_genes.output.gff,
        annotations=rules.eggnog_mapper_per_mag.output.annotations
    output:
        gff=os.path.join(RESULTS_DIR, "bins", "protein_annotation", "eggnog", "{mag}", "{mag}.gff3"),
        ribosomal=os.path.join(RESULTS_DIR, "bins", "protein_annotation", "eggnog", "{mag}", "{mag}.ribosomal_genes.txt")
    shell:
        """python scripts/annotate_mag_gff.py --gff {input.gff:q} --annotations {input.annotations:q} \
            --output {output.gff:q} --ribosomal {output.ribosomal:q}"""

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
        proteins = rules.prepare_mag_genes.output.faa,
        update = rules.defenseFinder_update.output
    output:
        systems=os.path.join(RESULTS_DIR, "bins", "protein_annotation", "defenseFinder", "defenseFinder_{mag}", "{mag}_defense_finder_systems.tsv"),
        genes=os.path.join(RESULTS_DIR, "bins", "protein_annotation", "defenseFinder", "defenseFinder_{mag}", "{mag}_defense_finder_genes.tsv")
    log: os.path.join(RESULTS_DIR, "logs", "defensefinder_{mag}.log")
    conda: os.path.join(ENV_DIR, "defensefinder.yaml")
    threads: config['defensefinder']['threads']
    message: "Running defenseFinder on each MAG separately"
    shell:
        """(date && defense-finder run -w {threads} --preserve-raw --antidefensefinder -o $(dirname {output.systems:q}) {input.proteins:q} && date) &> {log:q}"""

def outputs_defenseFinder_mags(wildcards, table):
    output_paths = [os.path.join(RESULTS_DIR, "bins", "protein_annotation", "defenseFinder", f"defenseFinder_{i}", f"{i}_defense_finder_{table}.tsv") for i in analysis_mag_ids()]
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

# Each annotated GFF embeds its contig sequences for theBIGbam.
def outputs_eggnog_mags(wildcards):
    return expand(rules.annotate_mag_gff.output.gff, mag=analysis_mag_ids())

rule collect_mag_gff:
    input: outputs_eggnog_mags
    output: directory(os.path.join(RESULTS_DIR, "bins", "protein_annotation", "eggnog", "all_MAGs_eggnog"))
    shell:
        """rm -rf {output:q}
        mkdir -p {output:q}
        cp {input:q} {output:q}/"""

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
        annotations = rules.collect_mag_gff.output,
        defenseFinder = rules.reformat_defence_results.output
    output: directory(os.path.join(RESULTS_DIR, "bins", "protein_annotation", "annotations_on_mags_enriched"))
    conda: os.path.join(ENV_DIR, "thebigbam.yaml")
    log: os.path.join(RESULTS_DIR, "logs", "combine_mag_annotations.log")
    shell:
        """(date && 
        thebigbam add-contig-annotations -g {input.annotations:q} --csv {input.defenseFinder} \
            --match-by feature_type,locus_tag --prefix defensefinder_ --keep-multiple -o {output} &&
        date) &> {log}"""
