set.seed(123)
suppressPackageStartupMessages(library(glmnet))

source_dir <- "/Users/a123123/Downloads/GSE57218"
out_dir <- file.path(getwd(), "output", "ml_gene_lists")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

candidate <- read.csv(file.path(source_dir, "17gen.csv"), stringsAsFactors = FALSE)$ID
expr <- read.csv(file.path(source_dir, "GSE57218data.csv"), row.names = 1, check.names = FALSE)
clin <- read.csv(file.path(source_dir, "GSE57218clinical.csv"), stringsAsFactors = FALSE)
sample_ids <- intersect(clin$ID, colnames(expr))
clin <- clin[match(sample_ids, clin$ID), , drop = FALSE]
X <- t(as.matrix(expr[candidate, sample_ids, drop = FALSE]))
y <- as.integer(clin$group)
stopifnot(identical(rownames(X), clin$ID), all(y %in% 0:1))

set.seed(123)
lasso <- cv.glmnet(X, y, family = "binomial", alpha = 1, nfolds = 10,
                   type.measure = "deviance")
extract_coef <- function(s) {
  z <- as.matrix(coef(lasso, s = s))
  data.frame(Gene = rownames(z)[z[, 1] != 0 & rownames(z) != "(Intercept)"],
             Coefficient = z[z[, 1] != 0 & rownames(z) != "(Intercept)", 1],
             row.names = NULL)
}
lasso_min <- extract_coef("lambda.min")
lasso_1se <- extract_coef("lambda.1se")
write.csv(lasso_min, file.path(out_dir, "LASSO_lambda_min.csv"), row.names = FALSE)
write.csv(lasso_1se, file.path(out_dir, "LASSO_lambda_1se.csv"), row.names = FALSE)

# Recover the exact saved XGBoost+SHAP model instead of refitting it.
saved <- new.env()
load(file.path(source_dir, ".RData"), envir = saved)
mean_shap <- saved$shap_values$mean_shap_score
shap_table <- data.frame(
  Rank = seq_along(mean_shap),
  Gene = names(sort(mean_shap, decreasing = TRUE)),
  Mean_abs_SHAP = as.numeric(sort(mean_shap, decreasing = TRUE))
)
write.csv(shap_table, file.path(out_dir, "XGBoost_SHAP_complete_ranking.csv"), row.names = FALSE)
write.csv(data.frame(Gene = candidate), file.path(out_dir, "Candidate_16_genes.csv"), row.names = FALSE)

cat("LASSO lambda.min =", lasso$lambda.min, "\n")
print(lasso_min)
cat("LASSO lambda.1se =", lasso$lambda.1se, "\n")
print(lasso_1se)
cat("\nRecovered XGBoost+SHAP ranking:\n")
print(shap_table)
