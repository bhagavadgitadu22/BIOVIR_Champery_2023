library(gRodon)
library(Biostrings)
set.seed(1)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 7) {
    stop("Usage: grodon_script_per_MAG.R MAG FFN MAG_REPORT RIBOSOMAL_IDS GENOME_TYPE TEMPERATURE OUTPUT")
}
sample <- args[1]
qc <- read.delim(args[3], check.names = FALSE, stringsAsFactors = FALSE)
row <- qc[qc$Name == sample & qc$Representation == "Representative", , drop = FALSE]
if (nrow(row) != 1) stop(paste("Expected one representative QC row for", sample))
genome_type <- args[5]
model_mode <- if (genome_type == "eukaryotic") {
    "eukaryote"
} else if (row$Quality_level[[1]] == "NC") {
    "full"
} else {
    "partial"
}
temperature <- if (args[6] == "none") "none" else as.numeric(args[6])
if (is.na(temperature)) stop("Temperature must be numeric or 'none'")
genes <- readDNAStringSet(args[2])
ribosomal <- readLines(args[4])
highly_expressed <- names(genes) %in% ribosomal
metadata <- data.frame(MAG=sample, Genome_type=genome_type,
                       Completeness=row$Completeness, Contamination=row$Contamination,
                       gRodon_mode=model_mode, Temperature=temperature,
                       Ribosomal_genes=sum(highly_expressed), stringsAsFactors=FALSE)
if (length(genes) == 0 || !any(highly_expressed)) {
    result <- data.frame(d=NA_real_, LowerCI=NA_real_, UpperCI=NA_real_)
    metadata$Status <- "not_estimated_no_ribosomal_genes"
} else {
    result <- as.data.frame(predictGrowth(genes, highly_expressed,
                                         mode=model_mode, temperature=temperature))
    metadata$Status <- if (all(is.finite(result$d))) "estimated" else "not_estimated"
}
write.csv(cbind(metadata, result), args[7], row.names=FALSE)
