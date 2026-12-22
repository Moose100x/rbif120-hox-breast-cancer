# Apply the audited HOXB7 pathway methods to the saved HOXB13 paired inputs.
args <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
project <- dirname(normalizePath(sub("^--file=", "", args)))
output <- file.path(project, "data", "analysis", "four_gene_epithelial_comparison",
                    "hoxb13_paired_exploratory")
gmt <- file.path(project, "data", "signatures", "wu_hox_programs_msigdb_2026.2.Hs.gmt")

gsea <- read.csv(file.path(output, "gsea_corrected.csv"), check.names = FALSE)
ranks <- read.delim(file.path(output, "wald_ranking.tsv"), check.names = FALSE)
counts <- read.csv(file.path(output, "raw_counts_filtered.csv"), row.names = 1,
                   check.names = FALSE)
metadata <- read.csv(file.path(output, "sample_metadata.csv"), row.names = 1)
stopifnot(nrow(counts) == 18L, length(unique(metadata$donor)) == 9L,
          identical(rownames(counts), rownames(metadata)), nrow(gsea) == 10L,
          !anyDuplicated(gsea$gene_set), !anyDuplicated(ranks$gene),
          all(is.finite(ranks$stat)), !is.unsorted(-ranks$stat),
          all(table(metadata$donor, metadata$status) == 1L),
          !"HOXB13" %in% colnames(counts))

pathways <- fgsea::gmtPathways(gmt)[gsea$gene_set]
stopifnot(identical(unname(lengths(lapply(pathways, intersect, ranks$gene))),
                    as.integer(gsea$mapped_gene_count)))
set.seed(20261121)
benchmark <- fgsea::fgseaSimple(
  pathways, setNames(ranks$stat, ranks$gene), nperm = 10000L, gseaParam = 1,
  scoreType = "std", minSize = 1, maxSize = nrow(ranks) - 1L,
  BPPARAM = BiocParallel::SerialParam()
)
benchmark <- benchmark[match(gsea$gene_set, benchmark$pathway), ]
stopifnot(identical(benchmark$pathway, gsea$gene_set))
if (!isTRUE(all.equal(benchmark$ES, gsea$enrichment_score, tolerance = 1e-12))) {
  warning("Custom and fgsea enrichment scores differ. Inspect order and exact rank ties.")
}

metadata$donor <- factor(metadata$donor)
metadata$status <- factor(metadata$status, levels = c("Undetected", "Detected"))
design <- model.matrix(~ donor + status, data = metadata)
stopifnot(qr(design)$rank == ncol(design))
contrast <- limma::makeContrasts(statusDetected, levels = design)
gene_sets <- lapply(pathways, intersect, colnames(counts))
stopifnot(all(lengths(gene_sets) >= 2L))
y <- edgeR::calcNormFactors(edgeR::DGEList(counts = t(counts)), method = "TMM")
v <- limma::voom(y, design, normalize.method = "none", plot = FALSE)

run_camera <- function(correlation) {
  result <- limma::camera(
    v, gene_sets, design, contrast, use.ranks = FALSE, allow.neg.cor = FALSE,
    inter.gene.cor = correlation, sort = FALSE, directional = TRUE
  )[gsea$gene_set, , drop = FALSE]
  stopifnot(isTRUE(all.equal(result$FDR, p.adjust(result$PValue, method = "BH"))))
  result
}
fixed <- run_camera(0.01)
estimated <- run_camera(NA_real_)
comparison <- data.frame(
  gene_set = gsea$gene_set, program = gsea$program,
  gsea_mapped_genes = gsea$mapped_gene_count, camera_mapped_genes = fixed$NGenes,
  gsea_es = gsea$enrichment_score, gsea_nes = gsea$normalized_enrichment_score,
  gsea_p = gsea$nominal_p_value, gsea_bh_q = gsea$bh_fdr_q_value,
  fgsea_es = benchmark$ES, fgsea_nes = benchmark$NES,
  fgsea_p = benchmark$pval, fgsea_bh_q = benchmark$padj,
  camera_direction = fixed$Direction, camera_fixed_p = fixed$PValue,
  camera_fixed_bh_q = fixed$FDR, camera_estimated_correlation = estimated$Correlation,
  camera_estimated_direction = estimated$Direction,
  camera_estimated_p = estimated$PValue, camera_estimated_bh_q = estimated$FDR
)
write.csv(comparison, file.path(output, "pathway_comparison.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(output, "r_session_info.txt"))
print(comparison[, c("program", "gsea_nes", "gsea_bh_q", "fgsea_bh_q",
                     "camera_fixed_bh_q", "camera_estimated_bh_q")], row.names = FALSE)
