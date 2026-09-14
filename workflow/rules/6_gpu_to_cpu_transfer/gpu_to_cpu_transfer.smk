# Explicit boundaries for moving GPU inputs and outputs between clusters.
GPU_MAG_ASSEMBLIES = expand(
    os.path.join(
        RESULTS_DIR, "megahit", "{assembly}_megahit",
        "{assembly}.filtered.renamed.contigs.fa",
    ),
    assembly=SAMPLES_MAG,
)

def gpu_mag_binning_bams(wildcards):
    """Resolve binning groups only when the MAG transfer branch is requested."""
    return sorted({
        os.path.join(
            RESULTS_DIR,
            "bins", "minimap2", "pairs_merged",
            f"{assembly}_vs_{sample}_sorted_mapping.bam",
        )
        for assembly in SAMPLES_MAG
        for sample in get_binning_group(assembly)
    })


def gpu_mag_binning_bam_indexes(wildcards):
    return [f"{bam}.bai" for bam in gpu_mag_binning_bams(wildcards)]

GPU_MAG_RESULTS = {
    "comebin": expand(
        os.path.join(
            RESULTS_DIR, "bins/{assembly}/comebin/comebin_res/comebin_res_bins"
        ),
        assembly=SAMPLES_MAG,
    ),
    "metacat": expand(
        os.path.join(RESULTS_DIR, "bins/{assembly}/metacat/bins"),
        assembly=SAMPLES_MAG,
    ),
}


# Reuse sample metadata inside RESULTS_DIR; stage only external tables.
try:
    Path(SAMPLES_FILE).resolve().relative_to(Path(RESULTS_DIR).resolve())
    GPU_SAMPLES_FILE = SAMPLES_FILE
except ValueError:
    GPU_SAMPLES_FILE = os.path.join(RESULTS_DIR, "transfer", "metadata", "samples.tsv")

    rule stage_gpu_samples:
        input:
            SAMPLES_FILE
        output:
            GPU_SAMPLES_FILE
        shell:
            """
            mkdir -p "$(dirname {output:q})"
            cp {input:q} {output:q}
            """


rule stage_gpu_binning:
    input:
        binning=BINNING_FILE
    output:
        binning=os.path.join(RESULTS_DIR, "transfer", "metadata", "binning_groups.tsv")
    shell:
        """
        mkdir -p "$(dirname {output.binning:q})"
        cp {input.binning:q} {output.binning:q}
        """


rule prepare_gpu_transfer_mags:
    input:
        samples=GPU_SAMPLES_FILE,
        binning=rules.stage_gpu_binning.output,
        assemblies=GPU_MAG_ASSEMBLIES,
        bams=gpu_mag_binning_bams,
        indexes=gpu_mag_binning_bam_indexes
    output:
        manifest=os.path.join(RESULTS_DIR, "transfer", "to_gpu", "mags", "manifest.tsv"),
        files=os.path.join(RESULTS_DIR, "transfer", "to_gpu", "mags", "files.txt"),
        checksums=os.path.join(RESULTS_DIR, "transfer", "to_gpu", "mags", "SHA256SUMS"),
        ready=os.path.join(RESULTS_DIR, "transfer", "to_gpu", "mags", "READY")
    params:
        results_dir=RESULTS_DIR
    message:
        "Verifying MAG-binning inputs required on the GPU cluster"
    script:
        "../../scripts/build_transfer_manifest.py"


rule prepare_gpu_transfer_viruses:
    input:
        samples=GPU_SAMPLES_FILE,
        viruses=rules.extract_dereplicated_circular_viral_contigs.output.circular_viruses,
        viral_proteins=rules.pharokka.output.faa
    output:
        manifest=os.path.join(RESULTS_DIR, "transfer", "to_gpu", "viruses", "manifest.tsv"),
        files=os.path.join(RESULTS_DIR, "transfer", "to_gpu", "viruses", "files.txt"),
        checksums=os.path.join(RESULTS_DIR, "transfer", "to_gpu", "viruses", "SHA256SUMS"),
        ready=os.path.join(RESULTS_DIR, "transfer", "to_gpu", "viruses", "READY")
    params:
        results_dir=RESULTS_DIR
    message:
        "Verifying viral-analysis inputs required on the GPU cluster"
    script:
        "../../scripts/build_transfer_manifest.py"


rule prepare_gpu_transfer:
    input:
        mags=rules.prepare_gpu_transfer_mags.output.ready,
        viruses=rules.prepare_gpu_transfer_viruses.output.ready


rule gpu_analysis_mags:
    input:
        comebin=GPU_MAG_RESULTS["comebin"],
        metacat=GPU_MAG_RESULTS["metacat"]


rule gpu_analysis_viruses:
    input:
        phastyle=rules.phastyle.output,
        empathi=rules.empathi.output


rule gpu_analysis:
    input:
        mags=rules.gpu_analysis_mags.input,
        viruses=rules.gpu_analysis_viruses.input


rule prepare_cpu_return_mags:
    input:
        rules.gpu_analysis_mags.input
    output:
        manifest=os.path.join(RESULTS_DIR, "transfer", "to_cpu", "mags", "manifest.tsv"),
        files=os.path.join(RESULTS_DIR, "transfer", "to_cpu", "mags", "files.txt"),
        checksums=os.path.join(RESULTS_DIR, "transfer", "to_cpu", "mags", "SHA256SUMS"),
        ready=os.path.join(RESULTS_DIR, "transfer", "to_cpu", "mags", "READY")
    params:
        results_dir=RESULTS_DIR
    message:
        "Verifying MAG-binning GPU results required by the CPU workflow"
    script:
        "../../scripts/build_transfer_manifest.py"


rule prepare_cpu_return_viruses:
    input:
        rules.gpu_analysis_viruses.input
    output:
        manifest=os.path.join(RESULTS_DIR, "transfer", "to_cpu", "viruses", "manifest.tsv"),
        files=os.path.join(RESULTS_DIR, "transfer", "to_cpu", "viruses", "files.txt"),
        checksums=os.path.join(RESULTS_DIR, "transfer", "to_cpu", "viruses", "SHA256SUMS"),
        ready=os.path.join(RESULTS_DIR, "transfer", "to_cpu", "viruses", "READY")
    params:
        results_dir=RESULTS_DIR
    message:
        "Verifying viral GPU results required by the CPU workflow"
    script:
        "../../scripts/build_transfer_manifest.py"


rule prepare_cpu_return:
    input:
        mags=rules.prepare_cpu_return_mags.output.ready,
        viruses=rules.prepare_cpu_return_viruses.output.ready
