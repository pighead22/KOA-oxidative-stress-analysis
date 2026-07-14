.libPaths(c("/Users/a123123/Library/R/arm64/4.4/library", .libPaths()))

suppressPackageStartupMessages(library(IOBR))

input_file <- "/Users/a123123/Downloads/first_pot/GSE57218data.csv"
output_dir <- "/Users/a123123/Documents/New project/outputs/cibersort_reproducibility"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

expr_log2 <- read.csv(input_file, row.names = 1, check.names = FALSE)
expr_log2 <- as.matrix(expr_log2)
storage.mode(expr_log2) <- "double"

# GSE57218 values are already on a log2 scale (approximately 6.5-15.5).
# CIBERSORT expects non-log expression; inverse-transform before microarray QN.
expr_linear <- 2^expr_log2

set.seed(20260714)
result <- deconvo_tme(
  eset = expr_linear,
  method = "cibersort",
  arrays = TRUE,
  perm = 1000
)

write.csv(
  result,
  file.path(output_dir, "CIBERSORT_LM22_full_output_1000_permutations.csv"),
  row.names = FALSE,
  quote = FALSE
)
saveRDS(result, file.path(output_dir, "CIBERSORT_LM22_full_output_1000_permutations.rds"))

p_col <- "P-value_CIBERSORT"
summary_table <- data.frame(
  total_samples = nrow(result),
  samples_p_lt_0_05 = sum(result[[p_col]] < 0.05, na.rm = TRUE),
  samples_p_le_0_05 = sum(result[[p_col]] <= 0.05, na.rm = TRUE),
  minimum_p = min(result[[p_col]], na.rm = TRUE),
  median_p = median(result[[p_col]], na.rm = TRUE),
  maximum_p = max(result[[p_col]], na.rm = TRUE)
)
write.csv(summary_table, file.path(output_dir, "CIBERSORT_run_summary.csv"), row.names = FALSE)

sink(file.path(output_dir, "sessionInfo.txt"))
cat("Input:", input_file, "\n")
cat("Input scale: log2; inverse transformed as 2^x before CIBERSORT\n")
cat("IOBR version:", as.character(packageVersion("IOBR")), "\n")
cat("IOBR GitHub SHA: 6a03ec6811f87590e0a888a92da392d1152505b3\n")
cat("CIBERSORT reference: LM22 (547 genes x 22 immune cell types)\n")
cat("Permutations: 1000\n")
cat("Microarray quantile normalization: enabled (arrays = TRUE)\n")
cat("Random seed: 20260714\n\n")
print(summary_table)
cat("\n")
print(sessionInfo())
sink()

print(summary_table)
