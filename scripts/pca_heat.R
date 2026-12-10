#!/usr/bin/env Rscript
# Sample-level QC of iCLIP libraries: correlation heatmap, PCA and dispersion
# plot from per-gene crosslink counts (after duplicate removal).
# Kristoffer Pors Jakobsen
#
# Usage: Rscript pca_heat.R count_list.csv samples.tsv out.pdf
#   count_list.csv: genes x samples (first column 'gene'), from merge_count_list.py
#   samples.tsv:    columns sample, condition, genotype (one row per sample)

suppressPackageStartupMessages({
  library(DESeq2)
  library(pheatmap)
  library(RColorBrewer)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) stop("Usage: pca_heat.R count_list.csv samples.tsv out.pdf")
count_file <- args[1]
sample_file <- args[2]
out_pdf <- args[3]

raw_counts <- read.csv(count_file, row.names = 1, check.names = FALSE)
metadata <- read.delim(sample_file, row.names = 1, check.names = FALSE)
metadata$condition <- factor(metadata$condition)
raw_counts <- raw_counts[, rownames(metadata), drop = FALSE]

dds <- DESeqDataSetFromMatrix(countData = as.matrix(raw_counts),
                              colData = metadata,
                              design = ~ 1)
dds <- estimateSizeFactors(dds)

# vst() needs at least ~1000 genes with counts; fall back to rlog for tiny data
n_expr <- sum(rowSums(counts(dds)) > 0)
vsd <- if (n_expr >= 1000) vst(dds, blind = TRUE) else rlog(dds, blind = TRUE)
vsd_cor <- cor(assay(vsd))

pdf(out_pdf, width = 8, height = 7)
pheatmap(vsd_cor,
         annotation_col = metadata[, c("condition", "genotype"), drop = FALSE],
         color = colorRampPalette(rev(brewer.pal(9, "RdBu")))(100),
         main = "Sample correlation (variance-stabilised counts)")
print(plotPCA(vsd, intgroup = "condition"))
if (ncol(dds) > 1) {
  dds_disp <- tryCatch(estimateDispersions(dds), error = function(e) NULL)
  if (!is.null(dds_disp)) plotDispEsts(dds_disp)
}
invisible(dev.off())
cat("Plots written to", out_pdf, "\n")
