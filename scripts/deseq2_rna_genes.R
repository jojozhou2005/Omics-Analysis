#!/usr/bin/env Rscript
# Per-gene differential expression (treatment vs control) from nf-core/rnaseq Salmon gene counts.
# Mirrors deseq2_peak_accessibility.R so RNA and ATAC calls are made the same way:
# same count filter, same |log2FC| > threshold test, same batch rule, same output columns.
#
# Usage: deseq2_rna_genes.R <salmon.merged.gene_counts.tsv> <samples.tsv> <rna_series> <control> <treatment>
#                           <outdir> [lfc_threshold]
#
# samples.tsv: config/microglia_rnaseq_samples.tsv (rna_series, sample, gsm, condition, batch; '#' lines skipped).
# A ~batch + condition design is used when the comparison's samples span >= 2 batches and batch
# is not confounded with condition; otherwise ~condition.

suppressPackageStartupMessages({
  library(DESeq2)
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% 6:7) stop("usage: deseq2_rna_genes.R counts samples rna_series control treatment outdir [lfc_threshold]")
counts_file <- args[1]; samples_file <- args[2]; series <- args[3]
control <- args[4]; treatment <- args[5]; outdir <- args[6]
lfc_threshold <- if (length(args) >= 7) as.numeric(args[7]) else 0
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

cnt <- fread(counts_file)
samples <- fread(cmd = paste("grep -v '^#'", shQuote(samples_file)))
samples <- samples[rna_series == series]
# "A+B" pools conditions A and B into one group (e.g. a genotype-pooled stroke contrast).
for (label in c(control, treatment)) samples[condition %in% strsplit(label, "+", fixed = TRUE)[[1]], condition := label]
samples <- samples[condition %in% c(control, treatment)]
stopifnot(nrow(samples) > 0, all(samples$sample %in% names(cnt)))

# Salmon estimated counts are fractional; DESeq2 needs integers (as in nf-core's own deseq2_qc).
mat <- round(as.matrix(cnt[, samples$sample, with = FALSE]))
rownames(mat) <- cnt$gene_id
mode(mat) <- "integer"

coldata <- data.frame(row.names = samples$sample,
                      condition = factor(make.names(samples$condition),
                                         levels = make.names(c(control, treatment))),
                      batch = factor(samples$batch))
if (nlevels(coldata$batch) >= 2 && qr(model.matrix(~batch + condition, coldata))$rank == 2 + nlevels(coldata$batch) - 1) {
  design <- ~batch + condition
} else {
  message("batch term dropped: one batch level or confounded with condition")
  coldata$batch <- NULL
  design <- ~condition
}

dds <- DESeqDataSetFromMatrix(mat, coldata, design = design)
dds <- dds[rowSums(counts(dds) >= 10) >= min(table(coldata$condition)), ]
dds <- DESeq(dds)

contrast <- c("condition", make.names(treatment), make.names(control))
res <- results(dds, contrast = contrast, lfcThreshold = lfc_threshold, altHypothesis = "greaterAbs")
shr <- lfcShrink(dds, contrast = contrast, res = res, type = "normal", quiet = TRUE)
gene_name <- cnt$gene_name[match(rownames(res), cnt$gene_id)]
out <- data.table(gene_id = rownames(res), gene_name = gene_name, baseMean = res$baseMean,
                  log2FC = res$log2FoldChange, lfcSE = res$lfcSE,
                  log2FC_shrunk = shr$log2FoldChange,
                  pvalue = res$pvalue, padj = res$padj)
fwrite(out, file.path(outdir, "gene_differential_expression.tsv"), sep = "\t", na = "NA")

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
  sprintf("genes_input=%d", nrow(mat)), sprintf("genes_tested=%d", nrow(out)),
  sprintf("padj_lt_0.05_up=%d", sum(out$padj < 0.05 & out$log2FC > 0, na.rm = TRUE)),
  sprintf("padj_lt_0.05_down=%d", sum(out$padj < 0.05 & out$log2FC < 0, na.rm = TRUE)),
  sprintf("size_factors=%s", paste(sprintf("%s:%.3f", colnames(dds), sizeFactors(dds)), collapse = ",")))
writeLines(summary_lines, file.path(outdir, "deseq2_summary.txt"))
cat(summary_lines, sep = "\n")
