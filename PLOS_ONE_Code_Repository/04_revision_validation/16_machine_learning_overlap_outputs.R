suppressPackageStartupMessages(library(ggplot2))

out_dir <- file.path(getwd(), "output", "ml_gene_lists")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

lasso_result <- read.csv(file.path(out_dir, "LASSO_lambda_min.csv"), stringsAsFactors = FALSE)
svm_result <- read.csv(file.path(out_dir, "SVM_RFE_selected_gene_ranking.csv"), stringsAsFactors = FALSE)
shap <- read.csv(file.path(out_dir, "XGBoost_SHAP_complete_ranking.csv"), stringsAsFactors = FALSE)
lasso <- lasso_result$Gene
svm <- svm_result$Gene
xgb <- head(shap$Gene, 7)

# Side-by-side selected lists for direct use as a supplementary CSV.
n_max <- max(length(lasso), length(svm), length(xgb))
pad <- function(x, n = n_max) c(x, rep(NA, n - length(x)))
selected_lists <- data.frame(
  Rank = seq_len(n_max),
  LASSO_Gene = pad(lasso),
  LASSO_Coefficient = pad(lasso_result$Coefficient),
  SVM_RFE_Gene = pad(svm),
  SVM_RFE_Importance = pad(svm_result$Overall),
  XGBoost_SHAP_Gene = pad(xgb),
  XGBoost_Mean_abs_SHAP = pad(shap$Mean_abs_SHAP[seq_len(7)])
)
write.csv(selected_lists, file.path(out_dir, "Selected_gene_lists_by_method.csv"),
          row.names = FALSE, na = "")

all_genes <- unique(c(lasso, svm, xgb))
membership <- data.frame(
  Gene = all_genes,
  LASSO_lambda_min = all_genes %in% lasso,
  SVM_RFE = all_genes %in% svm,
  XGBoost_SHAP_top7 = all_genes %in% xgb
)
membership$Methods_selected <- rowSums(membership[-1])
membership <- membership[order(-membership$Methods_selected, membership$Gene), ]
write.csv(membership, file.path(out_dir, "Three_method_membership.csv"), row.names = FALSE)

complete <- data.frame(
  Gene = shap$Gene,
  LASSO_selected = shap$Gene %in% lasso,
  LASSO_coefficient = lasso_result$Coefficient[match(shap$Gene, lasso_result$Gene)],
  SVM_RFE_selected = shap$Gene %in% svm,
  SVM_RFE_rank = svm_result$Rank[match(shap$Gene, svm_result$Gene)],
  SVM_RFE_importance = svm_result$Overall[match(shap$Gene, svm_result$Gene)],
  XGBoost_SHAP_selected_top7 = shap$Gene %in% xgb,
  XGBoost_SHAP_rank = shap$Rank,
  Mean_abs_SHAP = shap$Mean_abs_SHAP
)
write.csv(complete, file.path(out_dir, "Supplementary_ML_gene_selection_details.csv"),
          row.names = FALSE, na = "")

# Three-set Venn diagram with the recovered selection sets.
circle <- function(cx, cy, r, method) {
  theta <- seq(0, 2 * pi, length.out = 400)
  data.frame(x = cx + r * cos(theta), y = cy + r * sin(theta), Method = method)
}
circles <- rbind(
  circle(-0.65, 0.25, 1.15, "LASSO"),
  circle(0.65, 0.25, 1.15, "SVM-RFE"),
  circle(0, -0.65, 1.15, "XGBoost+SHAP")
)
labels <- data.frame(
  x = c(-1.25, 1.25, 0, 0, 0, -0.58, 0.58),
  y = c(0.55, 0.55, -1.25, -0.05, 0.55, -0.42, -0.42),
  label = c("LCN2, CCL4, HBB", "CCL3", "HBA2",
            "CYBA, SPP1", "", "CSF1, LOX", "FGF1, PSAT1")
)
p <- ggplot(circles, aes(x, y, color = Method, fill = Method)) +
  geom_polygon(alpha = 0.22, linewidth = 0) +
  geom_path(linewidth = 0.9) +
  geom_text(data = labels, aes(x, y, label = label), inherit.aes = FALSE,
            family = "Arial", size = 8 / .pt, lineheight = 0.95) +
  annotate("text", x = -1.45, y = 1.35, label = "LASSO (n = 7)",
           color = "#1F5AA6", family = "Arial", size = 8 / .pt) +
  annotate("text", x = 1.45, y = 1.35, label = "SVM-RFE (n = 5)",
           color = "#D66B00", family = "Arial", size = 8 / .pt) +
  annotate("text", x = 0, y = -1.95, label = "XGBoost+SHAP (n = 7)",
           color = "#147A4B", family = "Arial", size = 8 / .pt) +
  scale_color_manual(values = c(LASSO = "#1F5AA6", `SVM-RFE` = "#D66B00",
                                `XGBoost+SHAP` = "#147A4B"), guide = "none") +
  scale_fill_manual(values = c(LASSO = "#1F5AA6", `SVM-RFE` = "#D66B00",
                               `XGBoost+SHAP` = "#147A4B"), guide = "none") +
  coord_equal(xlim = c(-2.1, 2.1), ylim = c(-2.15, 1.65), clip = "off") +
  theme_void() + theme(plot.margin = margin(10, 10, 10, 10))

ggsave(file.path(out_dir, "Venn_LASSO_SVM_XGBoost_SHAP.pdf"), p,
       width = 7.2, height = 6.5, device = cairo_pdf)
ggsave(file.path(out_dir, "Venn_LASSO_SVM_XGBoost_SHAP.png"), p,
       width = 7.2, height = 6.5, dpi = 600, bg = "white")

cat("LASSO:", paste(lasso, collapse = ", "), "\n")
cat("SVM-RFE:", paste(svm, collapse = ", "), "\n")
cat("XGBoost+SHAP top 7:", paste(xgb, collapse = ", "), "\n")
cat("Three-method overlap:", paste(Reduce(intersect, list(lasso, svm, xgb)), collapse = ", "), "\n")
