input_dir <- "/Users/a123123/Documents/New project/outputs/cibersort_reproducibility"
clinical_file <- "/Users/a123123/Downloads/GSE57218/GSE57218clinical.csv"
expression_file <- "/Users/a123123/Downloads/first_pot/GSE57218data.csv"
standalone_file <- "/Users/a123123/Downloads/GSE57218/CIBERSORT-Results.txt"
output_dir <- file.path(input_dir, "figure_audit")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

cib <- read.csv(
  file.path(input_dir, "CIBERSORT_LM22_full_output_1000_permutations.csv"),
  check.names = FALSE
)
clinical <- read.csv(clinical_file, check.names = FALSE)
expr <- read.csv(expression_file, row.names = 1, check.names = FALSE)

group_map <- setNames(ifelse(clinical$group == 1, "OA", "Normal"), clinical$ID)
if (!setequal(cib$ID, names(group_map))) stop("CIBERSORT and clinical sample IDs do not match")
if (!all(cib$ID %in% colnames(expr))) stop("CIBERSORT and expression sample IDs do not match")

group <- factor(group_map[cib$ID], levels = c("Normal", "OA"))
if (!identical(as.integer(table(group)), c(7L, 33L))) stop("Unexpected group counts")

qc_cols <- c("P-value_CIBERSORT", "Correlation_CIBERSORT", "RMSE_CIBERSORT")
cell_cols <- setdiff(grep("_CIBERSORT$", colnames(cib), value = TRUE), qc_cols)

group_results <- do.call(rbind, lapply(cell_cols, function(cell) {
  test <- wilcox.test(cib[[cell]] ~ group, exact = FALSE)
  data.frame(
    Cell_type = sub("_CIBERSORT$", "", cell),
    Median_Normal = median(cib[[cell]][group == "Normal"]),
    Median_OA = median(cib[[cell]][group == "OA"]),
    P_value = test$p.value
  )
}))
group_results$FDR_BH <- p.adjust(group_results$P_value, method = "BH")
group_results <- group_results[order(group_results$P_value), ]
write.csv(group_results, file.path(output_dir, "CIBERSORT_group_comparison_Wilcoxon.csv"), row.names = FALSE)

genes <- c("CYBA", "SPP1")
cor_results <- do.call(rbind, lapply(genes, function(gene) {
  do.call(rbind, lapply(cell_cols, function(cell) {
    test <- cor.test(
      as.numeric(expr[gene, cib$ID]),
      cib[[cell]],
      method = "pearson"
    )
    data.frame(
      Gene = gene,
      Cell_type = sub("_CIBERSORT$", "", cell),
      Pearson_r = unname(test$estimate),
      P_value = test$p.value
    )
  }))
}))
cor_results$FDR_BH <- ave(
  cor_results$P_value,
  cor_results$Gene,
  FUN = function(x) p.adjust(x, method = "BH")
)
cor_results <- cor_results[order(cor_results$Gene, cor_results$P_value), ]
write.csv(cor_results, file.path(output_dir, "CYBA_SPP1_CIBERSORT_correlations.csv"), row.names = FALSE)

standalone <- read.table(standalone_file, header = TRUE, sep = "\t", check.names = FALSE, row.names = 1)
normalize_name <- function(x) gsub("_", " ", sub("_CIBERSORT$", "", x), fixed = TRUE)
corrected_names <- normalize_name(cell_cols)
match_index <- match(colnames(standalone), corrected_names)
if (anyNA(match_index)) stop("Could not match standalone CIBERSORT cell names")
corrected_fraction <- cib[, cell_cols[match_index], drop = FALSE]
rownames(corrected_fraction) <- cib$ID
colnames(corrected_fraction) <- colnames(standalone)
corrected_fraction <- corrected_fraction[rownames(standalone), , drop = FALSE]
fraction_max_abs_difference <- max(abs(as.matrix(standalone) - as.matrix(corrected_fraction)))

old_iobr <- readRDS("/Users/a123123/Downloads/GSE57218/tme_combine_new.rds")
old_fraction <- old_iobr[, cell_cols, drop = FALSE]
old_fraction <- old_fraction[match(cib$ID, old_iobr$ID), , drop = FALSE]
iobr_max_abs_difference <- max(abs(as.matrix(old_fraction) - as.matrix(cib[, cell_cols])))

audit <- c(
  "Figure CIBERSORT audit",
  paste0("Samples: ", nrow(cib), " (Normal=7, OA=33)"),
  "Unified run: IOBR 0.99.0, LM22, arrays=TRUE, 1000 permutations, seed=20260714",
  paste0("Samples with CIBERSORT P<0.05: ", sum(cib[["P-value_CIBERSORT"]] < 0.05), "/", nrow(cib)),
  paste0("Panel A/C standalone fractions vs unified run max absolute difference: ", signif(fraction_max_abs_difference, 6)),
  paste0("Old IOBR fractions vs unified run max absolute difference: ", signif(iobr_max_abs_difference, 6)),
  paste0("Unadjusted group comparisons P<0.05: ", sum(group_results$P_value < 0.05)),
  paste0("BH-adjusted group comparisons FDR<0.05: ", sum(group_results$FDR_BH < 0.05)),
  "CIBERSORT results should be considered exploratory because only one sample met the permutation P-value threshold."
)
writeLines(audit, file.path(output_dir, "Figure_CIBERSORT_audit_summary.txt"))
cat(paste(audit, collapse = "\n"), "\n")
