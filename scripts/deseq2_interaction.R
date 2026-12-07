#!/usr/bin/env Rscript
# Within-study interaction: does the treatment effect on accessibility differ between groups
# (e.g. LPS effect at 14 mo vs 3 mo) when both are measured in the same study, against their own
# controls? Comparing effects across studies confounds the factor with lab, dose, timing and
# isolation, so this is only run inside one study.
#
# Usage: deseq2_interaction.R <featureCounts.txt> <samples.tsv> <outdir> <condition_map>
#   condition_map: "cond=group:treatment;cond=group:treatment;..."; the first group listed and the
#   first treatment listed are the reference levels.
#   e.g. "3month,PBS_PBS=3mo:PBS;3month,LPS_LPS=3mo:LPS;14month,PBS_PBS=14mo:PBS;..."
#
# Design ~ group + group:treatment (Wald test, no |log2FC| threshold, BH FDR).
# Outputs:
#   lps_effect_<group>.tsv            treatment effect within each group
#   interaction_<group>_vs_<ref>.tsv  difference of treatment effects (group - reference)
#   interaction_summary.txt           tested / FDR counts per term

suppressPackageStartupMessages({
  library(DESeq2)
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4) stop("usage: deseq2_interaction.R counts samples outdir condition_map")
counts_file <- args[1]; samples_file <- args[2]; outdir <- args[3]; cmap <- args[4]
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

pairs <- strsplit(strsplit(cmap, ";", fixed = TRUE)[[1]], "=", fixed = TRUE)
map <- data.table(condition = sapply(pairs, `[`, 1),
                  group = sub(":.*", "", sapply(pairs, `[`, 2)),
                  treatment = sub(".*:", "", sapply(pairs, `[`, 2)))

fc <- fread(counts_file, skip = 1)
mat <- as.matrix(fc[, 7:ncol(fc)])
rownames(mat) <- fc$Geneid
colnames(mat) <- sub("\\.sorted\\.bam$", "", basename(colnames(mat)))

samples <- fread(samples_file)
samples <- samples[run_accession %in% colnames(mat) & condition %in% map$condition]
mat <- mat[, samples$run_accession, drop = FALSE]
if ("gsm" %in% names(samples) && anyDuplicated(samples$gsm)) {   # sum technical runs per GSM
  mat <- sapply(split(samples$run_accession, samples$gsm), function(r) rowSums(mat[, r, drop = FALSE]))
  samples <- unique(samples[, .(run_accession = gsm, condition)])
  mat <- mat[, samples$run_accession, drop = FALSE]
}
samples <- merge(samples, map, by = "condition", sort = FALSE)
mat <- mat[, samples$run_accession, drop = FALSE]
coldata <- data.frame(row.names = samples$run_accession,
                      group = factor(samples$group, levels = unique(map$group)),
                      treatment = factor(samples$treatment, levels = unique(map$treatment)))
print(table(coldata$group, coldata$treatment))

if (any(table(coldata$group, coldata$treatment) < 2)) stop("a group x treatment cell has < 2 passing replicates")
dds <- DESeqDataSetFromMatrix(mat, coldata, design = ~group + group:treatment)
dds <- dds[rowSums(counts(dds) >= 10) >= min(table(coldata$group, coldata$treatment)), ]
dds <- DESeq(dds)
print(resultsNames(dds))
trt <- levels(coldata$treatment)[2]
ref <- levels(coldata$group)[1]

write_res <- function(res, file) {
  out <- data.table(peak_id = rownames(res), baseMean = res$baseMean, log2FC = res$log2FoldChange,
                    lfcSE = res$lfcSE, pvalue = res$pvalue, padj = res$padj)
  fwrite(out, file.path(outdir, file), sep = "\t", na = "NA")
  c(file = file, tested = sum(!is.na(out$pvalue)), with_padj = sum(!is.na(out$padj)),
    fdr05_up = sum(out$padj < 0.05 & out$log2FC > 0, na.rm = TRUE),
    fdr05_down = sum(out$padj < 0.05 & out$log2FC < 0, na.rm = TRUE),
    fdr10_any = sum(out$padj < 0.1, na.rm = TRUE))
}
summ <- list()
for (g in levels(coldata$group)) {
  nm <- make.names(sprintf("group%s:treatment%s", g, trt))
  summ[[length(summ) + 1]] <- write_res(results(dds, name = nm), sprintf("lps_effect_%s.tsv", g))
}
for (g in levels(coldata$group)[-1]) {
  a <- make.names(sprintf("group%s:treatment%s", g, trt))
  b <- make.names(sprintf("group%s:treatment%s", ref, trt))
  summ[[length(summ) + 1]] <- write_res(results(dds, contrast = list(a, b)),
                                        sprintf("interaction_%s_vs_%s.tsv", g, ref))
}
summ <- rbindlist(lapply(summ, as.list))
fwrite(summ, file.path(outdir, "interaction_summary.tsv"), sep = "\t")
print(summ)
