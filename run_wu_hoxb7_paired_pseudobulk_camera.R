args <- commandArgs(trailingOnly = FALSE)
script_arg <- grep("^--file=", args, value = TRUE)
if (length(script_arg) != 1L) {
  stop("Could not resolve script location from Rscript arguments.")
}
project_dir <- dirname(normalizePath(sub("^--file=", "", script_arg)))
output_dir <- file.path(project_dir, "data", "analysis", "wu_hox_programs")

required_packages <- c("edgeR", "limma", "jsonlite")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  stop(
    "Required R packages are missing: ",
    paste(missing_packages, collapse = ", ")
  )
}

count_path <- file.path(
  output_dir,
  "wu_hoxb7_paired_pseudobulk_de_raw_counts_filtered.csv"
)
metadata_path <- file.path(
  output_dir,
  "wu_hoxb7_paired_pseudobulk_de_sample_metadata.csv"
)
gmt_path <- file.path(
  project_dir,
  "data",
  "signatures",
  "wu_hox_programs_msigdb_2026.2.Hs.gmt"
)
gsea_path <- file.path(
  output_dir,
  "wu_hoxb7_paired_pseudobulk_gsea_results.csv"
)

count_table <- read.csv(
  count_path,
  row.names = 1,
  check.names = FALSE,
  stringsAsFactors = FALSE
)
counts <- as.matrix(count_table)
storage.mode(counts) <- "numeric"
if (anyNA(counts) || any(!is.finite(counts)) || any(counts < 0)) {
  stop("Existing pseudobulk count matrix contains invalid values.")
}
if (any(counts != round(counts))) {
  stop("Existing pseudobulk count matrix is not integer-valued.")
}
storage.mode(counts) <- "integer"
if (anyDuplicated(rownames(counts)) || anyDuplicated(colnames(counts))) {
  stop("Pseudobulk sample IDs and gene identifiers must be unique.")
}

metadata <- read.csv(
  metadata_path,
  row.names = 1,
  check.names = FALSE,
  stringsAsFactors = FALSE
)
if (!identical(rownames(counts), rownames(metadata))) {
  stop("Count rows and metadata sample IDs/order do not match.")
}
if (!all(c("donor", "status") %in% colnames(metadata))) {
  stop("Sample metadata must contain donor and status.")
}
if (nrow(counts) != 24L || length(unique(metadata$donor)) != 12L) {
  stop("Expected the existing 24 pseudobulks from 12 donor pairs.")
}
metadata$donor <- factor(metadata$donor, levels = sort(unique(metadata$donor)))
metadata$status <- factor(
  metadata$status,
  levels = c("Undetected", "Detected")
)
if (anyNA(metadata$donor) || anyNA(metadata$status)) {
  stop("Unexpected missing donor/status values.")
}
paired_status <- table(metadata$donor, metadata$status)
if (!all(paired_status == 1L)) {
  stop("Each donor must have exactly one sample per detection status.")
}

design <- model.matrix(~ donor + status, data = metadata)
if (qr(design)$rank != ncol(design)) {
  stop("Donor-blocked design matrix is not full rank.")
}
contrast <- limma::makeContrasts(statusDetected, levels = design)

gene_sets_to_test <- c(
  "HALLMARK_FATTY_ACID_METABOLISM",
  "HALLMARK_CHOLESTEROL_HOMEOSTASIS",
  "REACTOME_PHOSPHOLIPID_METABOLISM",
  "REACTOME_MEMBRANE_TRAFFICKING",
  "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
  "HALLMARK_HYPOXIA",
  "HALLMARK_E2F_TARGETS",
  "HALLMARK_G2M_CHECKPOINT",
  "HALLMARK_ANGIOGENESIS",
  "REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION"
)
gmt_lines <- readLines(gmt_path, warn = FALSE, encoding = "UTF-8")
gmt_fields <- strsplit(gmt_lines, "\t", fixed = TRUE)
gmt_names <- vapply(gmt_fields, `[`, character(1), 1L)
if (anyDuplicated(gmt_names)) {
  stop("GMT contains duplicate gene-set names.")
}
missing_sets <- setdiff(gene_sets_to_test, gmt_names)
if (length(missing_sets)) {
  stop("GMT is missing: ", paste(missing_sets, collapse = ", "))
}

gene_universe <- colnames(counts)
gene_sets <- lapply(gene_sets_to_test, function(set_name) {
  fields <- gmt_fields[[match(set_name, gmt_names)]]
  intersect(unique(fields[-c(1L, 2L)]), gene_universe)
})
names(gene_sets) <- gene_sets_to_test
if (any(lengths(gene_sets) < 2L)) {
  stop("At least one pathway has fewer than two genes in the fixed universe.")
}

# Keep the exact gene universe from the paired DE input; do not filter again.
y <- edgeR::DGEList(counts = t(counts))
y <- edgeR::calcNormFactors(y, method = "TMM")
v <- limma::voom(
  y,
  design = design,
  normalize.method = "none",
  plot = FALSE
)

# Full-data CAMERA uses the voom expression matrix and precision weights.
# The standard CAMERA inter-gene correlation assumption (0.01) is explicit.
camera_result <- limma::camera(
  y = v,
  index = gene_sets,
  design = design,
  contrast = contrast,
  use.ranks = FALSE,
  allow.neg.cor = FALSE,
  inter.gene.cor = 0.01,
  sort = FALSE,
  directional = TRUE
)
camera_result$gene_set <- rownames(camera_result)
rownames(camera_result) <- NULL
camera_result$BH_q_value <- p.adjust(camera_result$PValue, method = "BH")
if (!isTRUE(all.equal(
  camera_result$BH_q_value,
  camera_result$FDR,
  tolerance = 1e-12
))) {
  stop("Explicit BH adjustment differs from CAMERA's reported FDR.")
}

gsea <- read.csv(gsea_path, check.names = FALSE, stringsAsFactors = FALSE)
if (anyDuplicated(gsea$gene_set)) {
  stop("Saved GSEA results contain duplicate pathway names.")
}
if (!setequal(camera_result$gene_set, gsea$gene_set)) {
  stop("CAMERA pathways do not match the saved ten-pathway GSEA results.")
}
gsea <- gsea[
  match(camera_result$gene_set, gsea$gene_set),
  c(
    "gene_set",
    "program",
    "mapped_gene_count",
    "normalized_enrichment_score",
    "nominal_p_value",
    "bh_fdr_q_value"
  ),
  drop = FALSE
]
camera_result <- merge(
  camera_result,
  gsea,
  by = "gene_set",
  sort = FALSE
)
camera_result$CAMERA_direction <- ifelse(
  camera_result$Direction == "Up",
  "HOXB7-Detected",
  "HOXB7-Undetected"
)
camera_result$GSEA_direction <- ifelse(
  camera_result$normalized_enrichment_score > 0,
  "HOXB7-Detected",
  "HOXB7-Undetected"
)
camera_result$direction_agreement <- (
  camera_result$CAMERA_direction == camera_result$GSEA_direction
)
camera_result$GSEA_BH_q_lt_0_05 <- camera_result$bh_fdr_q_value < 0.05
camera_result$CAMERA_BH_q_lt_0_05 <- camera_result$BH_q_value < 0.05
camera_result$significance_overlap <- ifelse(
  camera_result$GSEA_BH_q_lt_0_05 & camera_result$CAMERA_BH_q_lt_0_05,
  "Both",
  ifelse(
    camera_result$GSEA_BH_q_lt_0_05,
    "GSEA only",
    ifelse(camera_result$CAMERA_BH_q_lt_0_05, "CAMERA only", "Neither")
  )
)
camera_result <- camera_result[
  match(gene_sets_to_test, camera_result$gene_set),
  ,
  drop = FALSE
]

# limma supports per-set correlation estimation with inter.gene.cor=NA.
# Keep this as a separate sensitivity result; the fixed-0.01 primary result
# above remains unchanged.
camera_estimated <- limma::camera(
  y = v,
  index = gene_sets,
  design = design,
  contrast = contrast,
  use.ranks = FALSE,
  allow.neg.cor = FALSE,
  inter.gene.cor = NA,
  sort = FALSE,
  directional = TRUE
)
camera_estimated$gene_set <- rownames(camera_estimated)
rownames(camera_estimated) <- NULL
camera_estimated$BH_q_value <- p.adjust(camera_estimated$PValue, method = "BH")
camera_estimated <- camera_estimated[
  match(gene_sets_to_test, camera_estimated$gene_set),
  ,
  drop = FALSE
]
camera_estimated$CAMERA_estimated_direction <- ifelse(
  camera_estimated$Direction == "Up",
  "HOXB7-Detected",
  "HOXB7-Undetected"
)
fixed_for_comparison <- camera_result[
  match(camera_estimated$gene_set, camera_result$gene_set),
  c(
    "gene_set",
    "BH_q_value",
    "CAMERA_direction",
    "GSEA_direction",
    "direction_agreement"
  ),
  drop = FALSE
]
names(fixed_for_comparison)[names(fixed_for_comparison) == "BH_q_value"] <-
  "fixed_0_01_BH_q_value"
camera_estimated <- merge(
  camera_estimated,
  fixed_for_comparison,
  by = "gene_set",
  sort = FALSE
)
camera_estimated <- camera_estimated[
  match(gene_sets_to_test, camera_estimated$gene_set),
  ,
  drop = FALSE
]
camera_estimated$estimated_direction_agrees_with_GSEA <- (
  camera_estimated$CAMERA_estimated_direction ==
    camera_estimated$GSEA_direction
)
camera_estimated$fixed_and_estimated_directions_agree <- (
  camera_estimated$CAMERA_estimated_direction ==
    camera_estimated$CAMERA_direction
)

prefix <- "wu_hoxb7_paired_pseudobulk_camera"
results_path <- file.path(output_dir, paste0(prefix, "_results.csv"))
estimated_results_path <- file.path(
  output_dir,
  paste0(prefix, "_estimated_correlation_sensitivity.csv")
)
report_path <- file.path(output_dir, paste0(prefix, "_report.json"))
write.csv(camera_result, results_path, row.names = FALSE, na = "")
write.csv(
  camera_estimated,
  estimated_results_path,
  row.names = FALSE,
  na = ""
)

coverage <- lapply(seq_along(gene_sets), function(i) {
  list(
    gene_set = names(gene_sets)[i],
    input_gene_count = length(unique(gmt_fields[[match(
      names(gene_sets)[i],
      gmt_names
    )]][-c(1L, 2L)])),
    mapped_gene_count = length(gene_sets[[i]]),
    matches_original_gsea_coverage = (
      length(gene_sets[[i]]) ==
        gsea$mapped_gene_count[match(names(gene_sets)[i], gsea$gene_set)]
    )
  )
})
pathway_reports <- lapply(seq_len(nrow(camera_result)), function(i) {
  row <- camera_result[i, ]
  list(
    gene_set = row$gene_set,
    direction = row$CAMERA_direction,
    camera_p_value = row$PValue,
    camera_bh_q_value = row$BH_q_value,
    camera_significant_q_lt_0_05 = row$CAMERA_BH_q_lt_0_05,
    gsea_direction = row$GSEA_direction,
    gsea_nes = row$normalized_enrichment_score,
    gsea_nominal_p_value = row$nominal_p_value,
    gsea_bh_q_value = row$bh_fdr_q_value,
    direction_agreement = row$direction_agreement,
    significance_overlap = row$significance_overlap
  )
})
estimated_pathway_reports <- lapply(seq_len(nrow(camera_estimated)), function(i) {
  row <- camera_estimated[i, ]
  list(
    gene_set = row$gene_set,
    estimated_inter_gene_correlation = row$Correlation,
    direction = row$CAMERA_estimated_direction,
    camera_p_value = row$PValue,
    camera_bh_q_value = row$BH_q_value,
    significant_q_lt_0_05 = row$BH_q_value < 0.05,
    fixed_0_01_camera_bh_q_value = row$fixed_0_01_BH_q_value,
    fixed_and_estimated_directions_agree =
      row$fixed_and_estimated_directions_agree,
    direction_agrees_with_gsea = row$estimated_direction_agrees_with_GSEA
  )
})
report <- list(
  generated_at_utc = format(
    Sys.time(),
    tz = "UTC",
    format = "%Y-%m-%dT%H:%M:%SZ"
  ),
  method = list(
    test = "limma full-data camera()",
    model_formula = "~ donor + status",
    contrast = "Detected versus Undetected",
    normalization = "edgeR TMM effective library sizes",
    mean_variance = "limma voom; voom precision weights passed to camera()",
    inter_gene_correlation = list(
      value = 0.01,
      source = "limma camera() documented default, specified explicitly",
      estimation = "Fixed value; not estimated from these data",
      rationale = paste(
        "limma documentation describes 0.01 as a useful compromise between",
        "strict error-rate control and ranking biologically interpretable sets.",
        "The fixed value was not chosen because data estimation was unavailable."
      )
    ),
    use_ranks = FALSE,
    allow_negative_correlation = FALSE,
    multiple_testing = "Benjamini-Hochberg across the same ten prespecified pathways",
    input_count_matrix = basename(count_path),
    input_sample_metadata = basename(metadata_path),
    input_gene_count = ncol(counts),
    additional_gene_filtering = "None; used the existing DE-filtered count matrix unchanged",
    paired_samples = nrow(counts),
    donor_pairs = length(unique(metadata$donor)),
    pathway_coverage = coverage
  ),
  estimated_correlation_sensitivity = list(
    method = "Same limma full-data camera() model with inter.gene.cor=NA",
    estimation = paste(
      "CAMERA estimates one residual inter-gene correlation per gene set",
      "from the voom-weighted residuals of the fitted full-data model."
    ),
    residual_degrees_of_freedom = nrow(counts) - ncol(design),
    additional_gene_filtering = "None; same existing 13,748-gene input and pathways",
    pathways_with_estimable_correlation = sum(
      is.finite(camera_estimated$Correlation)
    ),
    estimated_correlation_range = range(
      camera_estimated$Correlation,
      na.rm = TRUE
    ),
    pathways_with_bh_q_lt_0_05 = sum(camera_estimated$BH_q_value < 0.05),
    directions_agree_with_fixed_0_01_camera = sum(
      camera_estimated$fixed_and_estimated_directions_agree
    ),
    directions_agree_with_gsea = sum(
      camera_estimated$estimated_direction_agrees_with_GSEA
    ),
    pathways = estimated_pathway_reports,
    output_csv = basename(estimated_results_path)
  ),
  software = list(
    R = R.version.string,
    limma = as.character(packageVersion("limma")),
    edgeR = as.character(packageVersion("edgeR")),
    jsonlite = as.character(packageVersion("jsonlite"))
  ),
  results_summary = list(
    pathways_tested = nrow(camera_result),
    camera_bh_q_lt_0_05 = sum(camera_result$BH_q_value < 0.05),
    direction_agreement_with_gsea = sum(camera_result$direction_agreement),
    significant_in_both = sum(camera_result$significance_overlap == "Both"),
    significant_gsea_only = sum(camera_result$significance_overlap == "GSEA only"),
    significant_camera_only = sum(camera_result$significance_overlap == "CAMERA only"),
    pathways = pathway_reports
  ),
  interpretation_note = paste(
    "CAMERA is a complementary competitive gene-set test. Its direction is",
    "relative to the Detected-versus-Undetected contrast. The fixed 0.01",
    "inter-gene correlation is limma's documented default; a separate",
    "per-set estimated-correlation sensitivity is also reported. Estimates",
    "are based on only 11 residual degrees of freedom and should be treated",
    "as uncertain. Results are exploratory with 12 donor pairs."
  )
)
jsonlite::write_json(
  report,
  report_path,
  pretty = TRUE,
  auto_unbox = TRUE,
  null = "null",
  digits = 8
)

cat("Full-data CAMERA completed using the existing paired pseudobulk counts.\n")
cat("Input genes:", ncol(counts), "| samples:", nrow(counts), "| donor pairs:",
    length(unique(metadata$donor)), "\n")
cat("Additional gene filtering: none | pathways:", nrow(camera_result),
    "| CAMERA BH q < 0.05:", sum(camera_result$BH_q_value < 0.05), "\n")
cat("Estimated-correlation sensitivity: residual df",
    nrow(counts) - ncol(design), "| estimated range",
    paste(signif(range(camera_estimated$Correlation, na.rm = TRUE), 4),
          collapse = " to "),
    "| BH q < 0.05:", sum(camera_estimated$BH_q_value < 0.05), "\n")
cat("Results:", results_path, "\n")
cat("Estimated-correlation sensitivity:", estimated_results_path, "\n")
cat("Report:", report_path, "\n")
