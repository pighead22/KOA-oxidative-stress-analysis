.libPaths(c(file.path(getwd(), ".Rlib"), "/Users/a123123/Rlibs", .libPaths()))
set.seed(123)

suppressPackageStartupMessages({
  library(caret)
  library(e1071)
})

source_dir <- "/Users/a123123/Downloads/GSE57218"
out_dir <- file.path(getwd(), "output", "ml_gene_lists")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

candidate <- read.csv(file.path(source_dir, "17gen.csv"), stringsAsFactors = FALSE)$ID
expr <- read.csv(file.path(source_dir, "GSE57218data.csv"), row.names = 1, check.names = FALSE)
clin <- read.csv(file.path(source_dir, "GSE57218clinical.csv"), stringsAsFactors = FALSE)
sample_ids <- intersect(clin$ID, colnames(expr))
clin <- clin[match(sample_ids, clin$ID), , drop = FALSE]
X <- as.data.frame(t(expr[candidate, sample_ids, drop = FALSE]))
y <- factor(clin$group, levels = c(0, 1), labels = c("Normal", "OA"))
stopifnot(identical(rownames(X), clin$ID))

ctrl <- rfeControl(
  functions = caretFuncs,
  method = "cv",
  number = 10,
  verbose = FALSE,
  returnResamp = "final"
)

set.seed(123)
rfe_result <- rfe(
  x = X,
  y = y,
  sizes = 2:5,
  rfeControl = ctrl,
  method = "svmRadial",
  tuneLength = 3
)

selected <- predictors(rfe_result)
selected_table <- data.frame(Rank = seq_along(selected), Gene = selected)
write.csv(selected_table, file.path(out_dir, "SVM_RFE_selected_genes.csv"), row.names = FALSE)
write.csv(rfe_result$results, file.path(out_dir, "SVM_RFE_cross_validation_performance.csv"), row.names = FALSE)

# The final fitted SVM only contains the selected subset; export its importance order.
importance <- varImp(rfe_result$fit)$importance
importance$Gene <- rownames(importance)
score_columns <- setdiff(names(importance), "Gene")
importance$Overall <- apply(importance[, score_columns, drop = FALSE], 1, max, na.rm = TRUE)
importance <- importance[order(importance$Overall, decreasing = TRUE), c("Gene", "Overall"), drop = FALSE]
rownames(importance) <- NULL
importance$Rank <- seq_len(nrow(importance))
importance <- importance[, c("Rank", "Gene", "Overall")]
write.csv(importance, file.path(out_dir, "SVM_RFE_selected_gene_ranking.csv"), row.names = FALSE)

saveRDS(rfe_result, file.path(out_dir, "SVM_RFE_result.rds"))
print(rfe_result)
cat("\nSelected genes:\n")
print(selected_table)
cat("\nSelected-gene importance:\n")
print(importance)
