# 1 – Setup and Libraries (GSE157103)
# Install BiocManager if not already installed
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

# Install required packages
BiocManager::install("GEOquery")
BiocManager::install("Biobase")
BiocManager::install("limma")

# Load libraries
library(GEOquery)
library(Biobase)
library(limma)
library(dplyr)
library(ggplot2)

# Set GEO Series ID explicitly
GSE157103_id <- "GSE157103"

# Download GEO metadata (Series Matrix file)
GSE157103_gse <- getGEO(GSE157103_id, GSEMatrix = TRUE)


# 2 – Download and Read Supplementary Files (GSE157103)
# Create directory for supplementary files
dir.create(GSE157103_id, showWarnings = FALSE)

# Download supplementary files
getGEOSuppFiles(GEO = GSE157103_id, baseDir = GSE157103_id)

# Paths to raw counts and TPM files
GSE157103_counts_file <- file.path(GSE157103_id, "GSE157103", "GSE157103_genes.ec.tsv.gz")
GSE157103_tpm_file    <- file.path(GSE157103_id, "GSE157103", "GSE157103_genes.tpm.tsv.gz")

# Read raw counts
GSE157103_counts <- read.table(gzfile(GSE157103_counts_file), header = TRUE, sep = "\t",
                               stringsAsFactors = FALSE, check.names = FALSE)
rownames(GSE157103_counts) <- GSE157103_counts[[1]]
GSE157103_counts <- GSE157103_counts[, -1, drop = FALSE]

# Read TPM values
GSE157103_tpm <- read.table(gzfile(GSE157103_tpm_file), header = TRUE, sep = "\t",
                            stringsAsFactors = FALSE, check.names = FALSE)
rownames(GSE157103_tpm) <- GSE157103_tpm[[1]]
GSE157103_tpm <- GSE157103_tpm[, -1, drop = FALSE]

# Save raw counts and TPM to CSV
write.csv(GSE157103_counts, file = paste0(GSE157103_id, "_raw_counts.csv"))
write.csv(GSE157103_tpm,    file = paste0(GSE157103_id, "_tpm.csv"))


#  3 – Metadata Extraction (GSE157103)
# Extract metadata from GEO object
GSE157103_metadata <- tryCatch(pData(GSE157103_gse[[1]]), error = function(e) NULL)

# Save metadata if available
if (!is.null(GSE157103_metadata)) {
  write.csv(GSE157103_metadata, file = paste0(GSE157103_id, "_metadata.csv"))
} else {
  message("No GSEMatrix metadata available for ", GSE157103_id)
}


#  4 – QC Plots Before Normalization (GSE157103)
# Boxplot of raw counts (log2 transformed)
png(file = paste0(GSE157103_id, "_boxplot_raw_counts.png"), width = 1600, height = 900)
boxplot(log2(GSE157103_counts + 1),
        main  = paste0(GSE157103_id, " Raw Counts (log2)"),
        xlab  = paste0(GSE157103_id, " Samples"),
        ylab  = paste0(GSE157103_id, " log2(counts + 1)"),
        las   = 2, outline = FALSE)
dev.off()

# Boxplot of TPM values (log2 transformed)
png(file = paste0(GSE157103_id, "_boxplot_tpm.png"), width = 1600, height = 900)
boxplot(log2(GSE157103_tpm + 1),
        main  = paste0(GSE157103_id, " TPM (log2)"),
        xlab  = paste0(GSE157103_id, " Samples"),
        ylab  = paste0(GSE157103_id, " log2(TPM + 1)"),
        las   = 2, outline = FALSE)
dev.off()


# 5 – Quantile Normalization (GSE157103)
# Quantile normalization on log2 raw counts
GSE157103_log_counts      <- log2(GSE157103_counts + 1)
GSE157103_log_counts_norm <- normalizeBetweenArrays(GSE157103_log_counts, method = "quantile")

# Boxplot after quantile normalization
png(file = paste0(GSE157103_id, "_boxplot_quantile_normalized.png"), width = 1600, height = 900)
boxplot(GSE157103_log_counts_norm,
        main  = paste0(GSE157103_id, " Quantile Normalized (log2)"),
        xlab  = paste0(GSE157103_id, " Samples"),
        ylab  = paste0(GSE157103_id, " log2(counts) quantile-normalized"),
        las   = 2, outline = FALSE)
dev.off()

# Save normalized matrix
write.csv(GSE157103_log_counts_norm, file = paste0(GSE157103_id, "_log2_quantile_normalized.csv"))


# 6 – Completion Message (GSE157103)
cat(GSE157103_id, " expression matrices processed.\n")
cat("Raw counts: ", GSE157103_id, "_raw_counts.csv\n", sep = "")
cat("TPM values: ", GSE157103_id, "_tpm.csv\n", sep = "")
if (!is.null(GSE157103_metadata)) cat("Metadata: ", GSE157103_id, "_metadata.csv\n", sep = "")
cat("Boxplots: ", GSE157103_id, "_boxplot_raw_counts.png, ",
    GSE157103_id, "_boxplot_tpm.png, ",
    GSE157103_id, "_boxplot_quantile_normalized.png\n", sep = "")
cat("Normalized matrix: ", GSE157103_id, "_log2_quantile_normalized.csv\n", sep = "")
cat("Processing complete for ", GSE157103_id, ".\n", sep = "")

list.files("GSE157103", recursive = TRUE)
head(GSE157103_counts[,1:5])
head(GSE157103_tpm[,1:5])

# End of script for GSE157103