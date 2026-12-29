#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(WGCNA))
options(stringsAsFactors = FALSE)
BASE <- "/home/fanxiaoyu/perturb_address_mapping_2026-12-23/08_address_discovery"
DATA <- file.path(BASE, "data"); RES <- file.path(BASE, "results")
try(enableWGCNAThreads(), silent = TRUE)
d <- read.csv(file.path(DATA, "wgcna_input_pseudobulk.csv"), check.names = FALSE)
rownames(d) <- d$sample_id; d$sample_id <- NULL
datExpr <- as.matrix(d); storage.mode(datExpr) <- "numeric"
cat("datExpr (samples x genes):", dim(datExpr), "\n")
gsg <- goodSamplesGenes(datExpr, verbose = 1); cat("goodSamplesGenes allOK:", gsg$allOK, "\n")
if (!gsg$allOK) datExpr <- datExpr[gsg$goodSamples, gsg$goodGenes]
powers <- c(1:10, seq(12, 20, by = 2))
sft <- pickSoftThreshold(datExpr, powerVector = powers, networkType = "signed", verbose = 0)
fi <- sft$fitIndices; fi$Power <- powers[seq_len(nrow(fi))]
write.csv(fi, file.path(RES, "wgcna_pb_soft_threshold.csv"), row.names = FALSE)
power <- sft$powerEstimate
if (is.na(power)) { ok <- which(fi$SFT.R.sq >= 0.85); power <- if (length(ok)) fi$Power[min(ok)] else fi$Power[which.max(fi$SFT.R.sq)]; cat("power fallback:", power, "\n") }
cat("chosen power:", power, "\n"); print(fi[, c("Power", "SFT.R.sq", "slope", "mean.k.")])
net <- blockwiseModules(datExpr, power = power, networkType = "signed", TOMType = "signed", corType = "pearson", minModuleSize = 20, mergeCutHeight = 0.25, numericLabels = TRUE, pamRespectsDendro = FALSE, maxBlockSize = ncol(datExpr) + 1, saveTOMs = FALSE, verbose = 2)
labels <- net$colors; MEs <- net$MEs
cat("module sizes:\n"); print(table(labels))
write.csv(data.frame(gene = names(labels), module = as.integer(labels)), file.path(RES, "wgcna_pb_gene_modules.csv"), row.names = FALSE)
write.csv(data.frame(sample_id = rownames(MEs), MEs, check.names = FALSE), file.path(RES, "wgcna_pb_module_eigengenes.csv"), row.names = FALSE)
kme <- signedKME(datExpr, MEs); summ <- list()
for (k in sort(unique(labels[labels > 0]))) {
  genes_k <- names(labels)[labels == k]; me_col <- paste0("ME", k)
  if (!(me_col %in% colnames(kme))) next
  v <- sort(kme[genes_k, me_col], decreasing = TRUE)
  summ[[length(summ) + 1]] <- data.frame(module = k, me = me_col, n_genes = length(genes_k), top10_hub_genes = paste(head(names(v), 10), collapse = ";"), top10_kME = paste(round(head(v, 10), 3), collapse = ";"))
  write.csv(data.frame(module = k, gene = names(v), kME = as.numeric(v)), file.path(RES, sprintf("wgcna_pb_module%d_kME.csv", k)), row.names = FALSE)
}
write.csv(do.call(rbind, summ), file.path(RES, "wgcna_pb_module_summary.csv"), row.names = FALSE)
cat("DONE\n")
