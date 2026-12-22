# Benchmark corrected preranked GSEA and refit CAMERA across donor omissions.
args <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
project <- dirname(normalizePath(sub("^--file=", "", args)))
input <- file.path(project, "data", "analysis", "wu_hox_programs")
output <- file.path(input, "week6_methodology_audit")
de_prefix <- "wu_hoxb7_paired_pseudobulk_de_"
camera_prefix <- "wu_hoxb7_paired_pseudobulk_camera_"

comparison <- read.csv(file.path(output, "gsea_custom_comparison.csv"))
ranks <- read.delim(file.path(output, "original_wald_ranking.tsv"))
stopifnot(nrow(ranks) == 13748L, !anyDuplicated(ranks$gene),
          all(is.finite(ranks$stat)), !is.unsorted(-ranks$stat),
          nrow(comparison) == 10L, !anyDuplicated(comparison$gene_set))
gmt_path <- file.path(project, "data", "signatures", "wu_hox_programs_msigdb_2026.2.Hs.gmt")
pathways <- fgsea::gmtPathways(gmt_path)[comparison$gene_set]
stats <- setNames(ranks$stat, ranks$gene)
stopifnot(identical(unname(lengths(lapply(pathways, intersect, ranks$gene))),
                    as.integer(comparison$mapped_gene_count)))
set.seed(20261121)
benchmark <- fgsea::fgseaSimple(
  pathways, stats, nperm = 10000L, gseaParam = 1, scoreType = "std",
  minSize = 1, maxSize = length(stats) - 1L,
  BPPARAM = BiocParallel::SerialParam()
)
benchmark <- benchmark[match(comparison$gene_set, benchmark$pathway), ]
stopifnot(identical(benchmark$pathway, comparison$gene_set),
          isTRUE(all.equal(benchmark$ES, comparison$enrichment_score, tolerance = 1e-12)),
          isTRUE(all.equal(benchmark$padj, p.adjust(benchmark$pval, "BH"))))
comparison$fgsea_es <- benchmark$ES
comparison$fgsea_nes <- benchmark$NES
comparison$fgsea_p <- benchmark$pval
comparison$fgsea_bh_q <- benchmark$padj
comparison$corrected_custom_p_minus_original <- comparison$corrected_custom_p - comparison$original_p
comparison$corrected_custom_q_minus_original <- comparison$corrected_custom_bh_q - comparison$original_bh_q
comparison$fgsea_p_minus_corrected_custom <- comparison$fgsea_p - comparison$corrected_custom_p
comparison$fgsea_q_minus_corrected_custom <- comparison$fgsea_bh_q - comparison$corrected_custom_bh_q
comparison$fgsea_nes_minus_corrected_custom <- comparison$fgsea_nes - comparison$corrected_custom_nes
comparison$original_q_lt_0_05 <- comparison$original_bh_q < 0.05
comparison$corrected_custom_q_lt_0_05 <- comparison$corrected_custom_bh_q < 0.05
comparison$fgsea_q_lt_0_05 <- comparison$fgsea_bh_q < 0.05
write.csv(comparison, file.path(output, "gsea_implementation_comparison.csv"), row.names = FALSE)

read_results <- function(prefix, suffix) {
  read.csv(file.path(input, paste0(prefix, suffix)), check.names = FALSE, row.names = 1)
}
counts <- t(as.matrix(read_results(de_prefix, "raw_counts_filtered.csv")))
metadata <- read_results(de_prefix, "sample_metadata.csv")
stopifnot(identical(colnames(counts), rownames(metadata)),
          nrow(counts) == 13748L, setequal(rownames(counts), names(stats)),
          nrow(metadata) == 24L, all(table(metadata$donor, metadata$status) == 1L))

camera_refit <- function(keep, omitted_donor) {
  md <- metadata[keep, , drop = FALSE]
  md$donor <- factor(md$donor, levels = sort(unique(md$donor)))
  md$status <- factor(md$status, levels = c("Undetected", "Detected"))
  design <- model.matrix(~ donor + status, md)
  stopifnot(qr(design)$rank == ncol(design))
  contrast <- limma::makeContrasts(statusDetected, levels = design)
  subset_counts <- counts[, keep, drop = FALSE]
  nonzero <- rowSums(subset_counts) > 0
  subset_counts <- subset_counts[nonzero, , drop = FALSE]
  indexes <- lapply(pathways, intersect, rownames(subset_counts))
  y <- edgeR::calcNormFactors(edgeR::DGEList(subset_counts), method = "TMM")
  v <- limma::voom(y, design = design, normalize.method = "none", plot = FALSE)
  fixed <- limma::camera(v, indexes, design, contrast,
                         use.ranks = FALSE, allow.neg.cor = FALSE,
                         inter.gene.cor = 0.01, sort = FALSE, directional = TRUE)
  estimated <- limma::camera(v, indexes, design, contrast,
                             use.ranks = FALSE, allow.neg.cor = FALSE,
                             inter.gene.cor = NA, sort = FALSE, directional = TRUE)
  data.frame(
    omitted_donor = omitted_donor, donor_pairs = nrow(md) / 2,
    genes_all_zero_after_omission = sum(!nonzero), gene_set = rownames(fixed),
    mapped_genes = fixed$NGenes, fixed_direction = fixed$Direction,
    fixed_p = fixed$PValue, fixed_bh_q = fixed$FDR,
    estimated_correlation = estimated$Correlation,
    estimated_direction = estimated$Direction,
    estimated_p = estimated$PValue, estimated_bh_q = estimated$FDR
  )
}
full <- camera_refit(rep(TRUE, nrow(metadata)), "none")
check_camera <- function(suffix, model) {
  saved <- read_results(camera_prefix, suffix)[full$gene_set, ]
  p_diff <- max(abs(full[[paste0(model, "_p")]] - saved$PValue))
  q_diff <- max(abs(full[[paste0(model, "_bh_q")]] - saved$BH_q_value))
  message(model, " CAMERA maximum absolute baseline differences: p = ", signif(p_diff, 5),
          ", q = ", signif(q_diff, 5))
  stopifnot(identical(full[[paste0(model, "_direction")]], saved$Direction),
            isTRUE(all.equal(full[[paste0(model, "_p")]], saved$PValue, tolerance = 1e-10)),
            isTRUE(all.equal(full[[paste0(model, "_bh_q")]], saved$BH_q_value, tolerance = 1e-10)))
}
check_camera("results.csv", "fixed")
check_camera("estimated_correlation_sensitivity.csv", "estimated")
fits <- do.call(rbind, lapply(sort(unique(metadata$donor)), function(donor) {
  camera_refit(metadata$donor != donor, donor)
}))
write.csv(rbind(full, fits), file.path(output, "camera_leave_one_donor_out.csv"), row.names = FALSE)
capture.output(sessionInfo(), file = file.path(output, "r_session_info.txt"))
