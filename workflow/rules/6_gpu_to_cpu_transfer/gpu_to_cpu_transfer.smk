# Explicit boundaries for moving GPU inputs and outputs between clusters.
GPU_ASSEMBLIES = expand(
    os.path.join(RESULTS_DIR, "megahit", "{assembly}_megahit", "{assembly}.filtered.renamed.contigs.fa"),
    assembly=SAMPLES_MAG,
)

GPU_BINNING_BAMS = sorted({
    os.path.join(
        RESULTS_DIR,
        "bins", "minimap2", "pairs_merged",
        f"{assembly}_vs_{sample}_sorted_mapping.bam",
    )
    for assembly in SAMPLES_MAG
    for sample in get_binning_group(assembly)
})

GPU_BINNING_BAM_INDEXES = [f"{bam}.bai" for bam in GPU_BINNING_BAMS]

rule prepare_gpu_transfer:
    input:
        assemblies=GPU_ASSEMBLIES,
        bams=GPU_BINNING_BAMS,
        indexes=GPU_BINNING_BAM_INDEXES,
        viruses=rules.fix_circular_viral_contigs.output.corrected,
        viral_proteins=rules.pharokka.output.faa
    output:
        manifest=os.path.join(RESULTS_DIR, "transfer", "to_gpu", "manifest.tsv"),
        files=os.path.join(RESULTS_DIR, "transfer", "to_gpu", "files.txt"),
        checksums=os.path.join(RESULTS_DIR, "transfer", "to_gpu", "SHA256SUMS"),
        ready=os.path.join(RESULTS_DIR, "transfer", "to_gpu", "READY")
    params:
        results_dir=RESULTS_DIR
    message:
        "Verifying inputs required on the GPU cluster"
    script:
        "../../scripts/build_transfer_manifest.py"

rule gpu_analysis:
    input:
        comebin=expand(
            os.path.join(RESULTS_DIR, "bins/{assembly}/comebin/comebin_res/comebin_res_bins"),
            assembly=SAMPLES_MAG,
        ),
        metacat=expand(
            os.path.join(RESULTS_DIR, "bins/{assembly}/metacat/bins"),
            assembly=SAMPLES_MAG,
        ),
        phastyle=rules.phastyle.output,
        empathi=rules.empathi.output

rule prepare_cpu_return:
    input:
        rules.gpu_analysis.input
    output:
        manifest=os.path.join(RESULTS_DIR, "transfer", "to_cpu", "manifest.tsv"),
        files=os.path.join(RESULTS_DIR, "transfer", "to_cpu", "files.txt"),
        checksums=os.path.join(RESULTS_DIR, "transfer", "to_cpu", "SHA256SUMS"),
        ready=os.path.join(RESULTS_DIR, "transfer", "to_cpu", "READY")
    params:
        results_dir=RESULTS_DIR
    message:
        "Verifying GPU results required by the CPU workflow"
    script:
        "../../scripts/build_transfer_manifest.py"
