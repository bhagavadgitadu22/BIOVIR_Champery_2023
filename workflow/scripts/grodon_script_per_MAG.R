library(gRodon)
library(Biostrings)

# Set a reproducible seed for stochastic internals.
set.seed(1)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4) {
    stop("Usage: grodon_script_per_MAG.R MAG INPUT_FFN MAG_REPORT OUTPUT")
}
sample <- args[1]
input <- args[2]
mag_report <- args[3]
output <- args[4]

qc <- read.delim(mag_report, check.names = FALSE, stringsAsFactors = FALSE)
required_columns <- c("Name", "Quality_level", "Representation")
missing_columns <- setdiff(required_columns, colnames(qc))
if (length(missing_columns) > 0) {
    stop(paste("MAG report is missing columns:", paste(missing_columns, collapse = ", ")))
}
row <- qc[qc$Name == sample & qc$Representation == "Representative", , drop = FALSE]
if (nrow(row) != 1) {
    stop(paste("Expected exactly one representative QC row for", sample, "but found", nrow(row)))
}
model_mode <- if (row$Quality_level[[1]] == "NC") "full" else "partial"

genes <- readDNAStringSet(input)
highly_expressed <- grepl("ribosomal (subunit )?protein", names(genes), ignore.case = T)

res_10 <- predictGrowth(
    genes,
    highly_expressed,
    mode = model_mode,
    temperature = 10
)
df_res_10 <- as.data.frame(res_10)
rownames(df_res_10) <- c(sample)
df_res_10$gRodon_mode <- model_mode

write.csv(df_res_10, output, row.names=TRUE)
