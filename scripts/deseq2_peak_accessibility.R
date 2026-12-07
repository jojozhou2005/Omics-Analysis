#!/usr/bin/env Rscript
# Per-peak differential accessibility (treatment vs control) from featureCounts
# fragment counts, using biological replicates as the unit of replication.
#
# Usage: deseq2_peak_accessibility.R <featureCounts.txt> <samples.tsv> <control> <treatment> <outdir>
#                                    [batches.tsv] [lfc_threshold]
#
# control / treatment may be "A+B" to pool conditions.
# batches.tsv (columns run_accession, batch) adds a batch term: ~batch + condition.
# lfc_threshold tests H0: |log2FC| <= threshold, so padj reflects effect size, not just
# non-zero change (important for very deeply sequenced studies).

suppressPackageStartupMessages({
  library(DESeq2)
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% 5:7) stop("usage: deseq2_peak_accessibility.R counts samples control treatment outdir [batches.tsv] [lfc_threshold]")
counts_file <- args[1]; samples_file <- args[2]
control <- args[3]; treatment <- args[4]; outdir <- args[5]
batch_file <- if (length(args) >= 6 && nzchar(args[6])) args[6] else ""
lfc_threshold <- if (length(args) >= 7) as.numeric(args[7]) else 0
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

fc <- fread(counts_file, skip = 1)
mat <- as.matrix(fc[, 7:ncol(fc)])
rownames(mat) <- fc$Geneid
colnames(mat) <- sub("\\.sorted\\.bam$", "", basename(colnames(mat)))

samples <- fread(samples_file)
# "A+B" pools conditions A and B into one group (e.g. a genotype-pooled stroke contrast).
pool <- function(x, label) { samples[condition %in% strsplit(label, "+", fixed = TRUE)[[1]], condition := label] }
pool(NULL, control); pool(NULL, treatment)
samples <- samples[run_accession %in% colnames(mat) & condition %in% c(control, treatment)]
stopifnot(nrow(samples) > 0, all(samples$run_accession %in% colnames(mat)))
mat <- mat[, samples$run_accession, drop = FALSE]

# The biological unit is the GSM: sum technical runs (multiple SRRs per GSM).
if ("gsm" %in% names(samples) && anyDuplicated(samples$gsm)) {
  mat <- sapply(split(samples$run_accession, samples$gsm), function(runs) rowSums(mat[, runs, drop = FALSE]))
  samples <- unique(samples[, .(run_accession = gsm, condition, gsm)])
  mat <- mat[, samples$run_accession, drop = FALSE]
}

# Strict QC rule (2026-12-06): fewer than 2 biological replicates in a group -> no test.
n_per_group <- table(factor(samples$condition, levels = c(control, treatment)))
if (any(n_per_group < 2)) {
  msg <- sprintf("SKIPPED: < 2 passing replicates (control %d, treatment %d) after QC exclusions",
                 n_per_group[[control]], n_per_group[[treatment]])
  writeLines(c(msg, sprintf("control=%s", control), sprintf("treatment=%s", treatment)), file.path(outdir, "deseq2_summary.txt"))
  message(msg); quit(save = "no", status = 0)
}
coldata <- data.frame(row.names = samples$run_accession,
                      condition = factor(make.names(samples$condition),
                                         levels = make.names(c(control, treatment))))
design <- ~condition
if (nzchar(batch_file)) {
  batches <- fread(batch_file)
  coldata$batch <- factor(batches$batch[match(rownames(coldata), batches$run_accession)])
  stopifnot(!anyNA(coldata$batch))
  # A batch term is only usable when the samples of this comparison span >= 2 batches and
  # batch is not confounded with condition (e.g. GSE220041 sham-vs-sham is all one batch).
  coldata$batch <- droplevels(coldata$batch)
  if (nlevels(coldata$batch) >= 2 && qr(model.matrix(~batch + condition, coldata))$rank == 2 + nlevels(coldata$batch) - 1) {
    design <- ~batch + condition
  } else {
    message("batch term dropped: one batch level or confounded with condition")
    coldata$batch <- NULL
  }
}
dds <- DESeqDataSetFromMatrix(mat, coldata, design = design)
dds <- dds[rowSums(counts(dds) >= 10) >= min(table(coldata$condition)), ]
dds <- DESeq(dds)

contrast <- c("condition", make.names(treatment), make.names(control))
res <- results(dds, contrast = contrast, lfcThreshold = lfc_threshold, altHypothesis = "greaterAbs")
shr <- lfcShrink(dds, contrast = contrast, res = res, type = "normal", quiet = TRUE)
out <- data.table(peak_id = rownames(res), baseMean = res$baseMean,
                  log2FC = res$log2FoldChange, lfcSE = res$lfcSE,
                  log2FC_shrunk = shr$log2FoldChange,
                  pvalue = res$pvalue, padj = res$padj)
fwrite(out, file.path(outdir, "peak_differential_accessibility.tsv"), sep = "\t", na = "NA")

# Replicate-structure QC: samples should separate by condition on PC1/PC2.
vsd <- vst(dds, blind = TRUE)
groups <- intersect(c("condition", "batch"), colnames(coldata))
pca <- plotPCA(vsd, intgroup = groups, returnData = TRUE)
fwrite(as.data.table(pca, keep.rownames = "sample"), file.path(outdir, "pca_vst.tsv"), sep = "\t")
pdf(file.path(outdir, "pca_vst.pdf"), width = 6, height = 5)
print(plotPCA(vsd, intgroup = groups))
invisible(dev.off())

summary_lines <- c(
  sprintf("design=%s", paste(deparse(design), collapse = "")),
  sprintf("lfc_threshold=%s", lfc_threshold),
  sprintf("control=%s", control), sprintf("treatment=%s", treatment),
  sprintf("n_control=%d", sum(coldata$condition == make.names(control))),
  sprintf("n_treatment=%d", sum(coldata$condition == make.names(treatment))),
  sprintf("peaks_input=%d", nrow(mat)), sprintf("peaks_tested=%d", nrow(out)),
  sprintf("padj_lt_0.05_up=%d", sum(out$padj < 0.05 & out$log2FC > 0, na.rm = TRUE)),
  sprintf("padj_lt_0.05_down=%d", sum(out$padj < 0.05 & out$log2FC < 0, na.rm = TRUE)),
  sprintf("size_factors=%s", paste(sprintf("%s:%.3f", colnames(dds), sizeFactors(dds)), collapse = ",")))
writeLines(summary_lines, file.path(outdir, "deseq2_summary.txt"))
cat(summary_lines, sep = "\n")
