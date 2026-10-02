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

rule metaeuk_contigs_per_mag:
    input:
        fasta=lambda wc: analysis_mag_inventory()[wc.mag]["FASTA"]
    output:
        database=directory(os.path.join(RESULTS_DIR, "bins", "protein_annotation", "metaeuk", "{mag}", "contigs_db"))
    conda: os.path.join(ENV_DIR, "metaeuk.yaml")
    threads: config["metaeuk"]["threads"]
    shell:
        """mkdir -p {output.database:q}
        metaeuk createdb {input.fasta:q} {output.database:q}/contigs --shuffle 0"""

rule metaeuk_per_mag:
    input:
        contigs=rules.metaeuk_contigs_per_mag.output.database,
        database=config["metaeuk"]["database"]
    output:
        faa=os.path.join(RESULTS_DIR, "bins", "protein_annotation", "metaeuk", "{mag}", "{mag}.fas"),
        ffn=os.path.join(RESULTS_DIR, "bins", "protein_annotation", "metaeuk", "{mag}", "{mag}.codon.fas"),
        gff=os.path.join(RESULTS_DIR, "bins", "protein_annotation", "metaeuk", "{mag}", "{mag}.gff"),
        headers=os.path.join(RESULTS_DIR, "bins", "protein_annotation", "metaeuk", "{mag}", "{mag}.headersMap.tsv")
    params:
        prefix=lambda wc, output: os.path.splitext(output.faa)[0],
        tmp=os.path.join(TMP_DIR, "metaeuk", "{mag}", "predict"),
        memory=config["metaeuk"]["memory"]
    threads: config["metaeuk"]["threads"]
    conda: os.path.join(ENV_DIR, "metaeuk.yaml")
    log: os.path.join(RESULTS_DIR, "logs", "metaeuk_{mag}.log")
    shell:
        """mkdir -p {params.tmp:q}
        metaeuk easy-predict {input.contigs:q}/contigs {input.database:q} {params.prefix:q} \
            {params.tmp:q} --threads {threads} --remove-tmp-files 1 --split-memory-limit {params.memory} > {log:q} 2>&1"""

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
        outdir=lambda wc, output: os.path.dirname(output.annotations),
        tmp=os.path.join(TMP_DIR, "eggnog", "{mag}")
    threads: config["eggnog_mapper"]["threads"]
    conda: os.path.join(ENV_DIR, "eggnog_mapper.yaml")
    log: os.path.join(RESULTS_DIR, "logs", "eggnog_{mag}.log")
    shell:
        """mkdir -p {params.outdir:q} {params.tmp:q}
        emapper.py --itype proteins -i {input.faa:q} --data_dir {input.database:q} \
            -m diamond --cpu {threads} --output {wildcards.mag:q} --output_dir {params.outdir:q} \
            --temp_dir {params.tmp:q} --override > {log:q} 2>&1"""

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

# DefenseFinder on balanced shards of complete MAG proteomes
rule defenseFinder_update:
    output: os.path.join(RESULTS_DIR, "logs", "defensefinder_update.txt")
    log: os.path.join(RESULTS_DIR, "logs", "defenseFinder_update.log")
    conda: os.path.join(ENV_DIR, "defensefinder.yaml")
    message: "Updating defenseFinder database"
    shell:
        """(date && defense-finder update && touch {output:q} && date) &> {log:q}"""

checkpoint split_mag_proteins_for_defense:
    input:
        proteins=lambda wc: expand(rules.prepare_mag_genes.output.faa, mag=analysis_mag_ids())
    output:
        shards=directory(os.path.join(RESULTS_DIR, "bins", "protein_annotation", "defenseFinder_shards", "proteins"))
    params:
        shard_count=config["defensefinder"]["shards"]
    conda: os.path.join(ENV_DIR, "defensefinder.yaml")
    message: "Splitting the MAG proteomes into up to 100 balanced DefenseFinder shards"
    script:
        "../../scripts/split_fasta_shards.py"

def mag_defense_shard_ids(wildcards):
    shard_dir = checkpoints.split_mag_proteins_for_defense.get().output.shards
    with open(os.path.join(shard_dir, "manifest.tsv")) as handle:
        next(handle)
        return [line.rstrip("\n").split("\t", 1)[0] for line in handle if line.strip()]

def mag_defense_shard_input(wildcards):
    shard_dir = checkpoints.split_mag_proteins_for_defense.get().output.shards
    return os.path.join(shard_dir, f"{wildcards.chunk}.faa")

def mag_defense_shard_outputs(kind):
    def resolve(wildcards):
        return expand(
            os.path.join(RESULTS_DIR, "bins", "protein_annotation", "defenseFinder_shards", "results", "{chunk}", f"{{chunk}}_defense_finder_{kind}.tsv"),
            chunk=mag_defense_shard_ids(wildcards),
        )
    return resolve

rule defenseFinder_mag_shard:
    input:
        proteins=mag_defense_shard_input,
        update=rules.defenseFinder_update.output
    output:
        systems=temp(os.path.join(RESULTS_DIR, "bins", "protein_annotation", "defenseFinder_shards", "results", "{chunk}", "{chunk}_defense_finder_systems.tsv")),
        genes=temp(os.path.join(RESULTS_DIR, "bins", "protein_annotation", "defenseFinder_shards", "results", "{chunk}", "{chunk}_defense_finder_genes.tsv"))
    log: os.path.join(RESULTS_DIR, "logs", "defenseFinder_mags", "{chunk}.log")
    conda: os.path.join(ENV_DIR, "defensefinder.yaml")
    threads: config['defensefinder']['threads']
    message: "Running DefenseFinder on MAG protein shard {wildcards.chunk}"
    shell:
        """
        (date &&
        defense-finder run -w {threads} --preserve-raw --antidefensefinder \
            -o $(dirname {output.systems:q}) {input.proteins:q} &&
        date) &> {log:q}
        """

rule defenseFinder_all_mags:
    input:
        systems=mag_defense_shard_outputs("systems"),
        genes=mag_defense_shard_outputs("genes")
    output:
        systems=os.path.join(RESULTS_DIR, "bins", "protein_annotation", "defenseFinder", "all_MAGs_defenseFinder_systems.tsv"),
        genes=os.path.join(RESULTS_DIR, "bins", "protein_annotation", "defenseFinder", "all_MAGs_defenseFinder_genes.tsv")
    message: "Validating and combining MAG DefenseFinder shard results"
    script:
        "../../scripts/combine_defensefinder_shards.py"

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
