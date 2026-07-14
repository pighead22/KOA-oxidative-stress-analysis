suppressPackageStartupMessages({
  library(ggplot2)
  library(grid)
})
set.seed(20260712)

out_dir <- file.path(getwd(), "output", "gse114007_corrected")
pred <- read.csv(file.path(out_dir, "sample_predictions.csv"), stringsAsFactors = FALSE)

roc_coordinates <- function(group, probability) {
  y <- as.integer(group == "OA")
  thresholds <- c(Inf, sort(unique(probability), decreasing = TRUE), -Inf)
  points <- lapply(thresholds, function(z) {
    classified <- probability >= z
    data.frame(
      FPR = sum(classified & y == 0) / sum(y == 0),
      TPR = sum(classified & y == 1) / sum(y == 1)
    )
  })
  unique(do.call(rbind, points))
}

make_panel <- function(data, title, main_label, secondary_label = NULL, panel_letter) {
  roc <- roc_coordinates(data$Group, data$Probability)
  p <- ggplot(roc, aes(FPR, TPR)) +
    geom_abline(slope = 1, intercept = 0, linetype = 2,
                color = "black", linewidth = 0.65) +
    geom_step(direction = "vh", color = "#FF0000", linewidth = 1.15) +
    annotate("text", x = 0.96, y = 0.09, label = main_label,
             hjust = 1, color = "#FF0000", size = 3.6) +
    coord_equal(xlim = c(-0.04, 1.04), ylim = c(-0.04, 1.04), expand = FALSE) +
    scale_x_continuous(breaks = seq(0, 1, 0.2)) +
    scale_y_continuous(breaks = seq(0, 1, 0.2)) +
    labs(title = title, x = "1 - Specificity", y = "Sensitivity") +
    theme_classic(base_size = 11) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 11),
      axis.line = element_line(linewidth = 0.65, color = "black"),
      axis.ticks = element_line(linewidth = 0.65, color = "black"),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.65),
      plot.margin = margin(18, 12, 10, 15)
    )
  if (!is.null(secondary_label)) {
    p <- p + annotate("text", x = 0.96, y = 0.035, label = secondary_label,
                      hjust = 1, color = "#555555", size = 3.15)
  }
  p + annotate("text", x = -0.035, y = 1.105, label = panel_letter,
               hjust = 0, vjust = 1, size = 5.2, fontface = "plain")
}

auc_value <- function(group, score) {
  y <- as.integer(group == "OA")
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  (sum(rank(score, ties.method = "average")[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

stratified_auc_ci <- function(group, score, B = 1000) {
  # Reuse the same stratified resamples within a cohort for reproducible, paired gene comparisons.
  set.seed(20260712 + length(group))
  y <- as.integer(group == "OA")
  i0 <- which(y == 0); i1 <- which(y == 1)
  values <- replicate(B, {
    index <- c(sample(i0, length(i0), replace = TRUE),
               sample(i1, length(i1), replace = TRUE))
    auc_value(group[index], score[index])
  })
  c(AUC = auc_value(group, score),
    Lower = unname(quantile(values, 0.025)),
    Upper = unname(quantile(values, 0.975)))
}

make_gene_panel <- function(gene_data, title, panel_letter) {
  colors <- c(CYBA = "#FF0000", SPP1 = "#007FB8")
  curves <- do.call(rbind, lapply(c("CYBA", "SPP1"), function(gene) {
    z <- roc_coordinates(gene_data$Group, gene_data[[gene]])
    z$Gene <- gene
    z
  }))
  aucs <- t(vapply(c("CYBA", "SPP1"), function(gene) {
    stratified_auc_ci(gene_data$Group, gene_data[[gene]], B = 1000)
  }, numeric(3)))
  labels <- data.frame(
    Gene = c("CYBA", "SPP1"),
    x = c(0.96, 0.96), y = c(0.10, 0.045),
    label = sprintf("%s  AUC: %.3f (95%% CI: %.3f-%.3f)",
                    c("CYBA", "SPP1"), aucs[, "AUC"], aucs[, "Lower"], aucs[, "Upper"])
  )
  ggplot(curves, aes(FPR, TPR, color = Gene)) +
    geom_abline(slope = 1, intercept = 0, linetype = 2, color = "black", linewidth = 0.65) +
    geom_step(direction = "vh", linewidth = 1.05) +
    geom_text(data = labels, aes(x, y, label = label, color = Gene),
              inherit.aes = FALSE, hjust = 1, size = 3.4) +
    scale_color_manual(values = colors, guide = "none") +
    coord_equal(xlim = c(-0.04, 1.04), ylim = c(-0.04, 1.04), expand = FALSE) +
    scale_x_continuous(breaks = seq(0, 1, 0.2)) +
    scale_y_continuous(breaks = seq(0, 1, 0.2)) +
    labs(title = title, x = "1 - Specificity", y = "Sensitivity") +
    theme_classic(base_size = 11) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 11),
      axis.line = element_line(linewidth = 0.65, color = "black"),
      axis.ticks = element_line(linewidth = 0.65, color = "black"),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.65),
      plot.margin = margin(18, 12, 10, 15)
    )
}

train <- pred[pred$Cohort == "GSE57218", ]
valid <- pred[pred$Cohort == "GSE114007", ]

p_train <- make_panel(
  train,
  "Training ROC: GSE57218",
  "Bootstrap-corrected AUC: 0.937 (95% CI: 0.681-0.971)",
  "Apparent AUC: 0.957",
  "A"
)

p_valid <- make_panel(
  valid,
  "Validation ROC: GSE114007",
  "AUC: 0.825 (95% CI: 0.681-0.936)",
  NULL,
  "B"
)

# Single-gene ROC curves use the same harmonized inputs as the two-gene model.
train_expr <- as.matrix(read.csv(
  "/Users/a123123/Downloads/GSE57218/GSE57218data.csv",
  row.names = 1, check.names = FALSE
))
train_clin <- read.csv("/Users/a123123/Downloads/GSE57218/GSE57218clinical.csv",
                       stringsAsFactors = FALSE)
train_ids <- intersect(colnames(train_expr), train_clin$ID)
train_clin <- train_clin[match(train_ids, train_clin$ID), , drop = FALSE]
train_gene <- data.frame(
  Group = ifelse(train_clin$group == 1, "OA", "Normal"),
  CYBA = as.numeric(train_expr["CYBA", train_ids]),
  SPP1 = as.numeric(train_expr["SPP1", train_ids])
)

valid_expr <- as.matrix(read.csv(
  file.path(out_dir, "GSE114007_TMM_logCPM.csv"),
  row.names = 1, check.names = FALSE
))
valid_clin <- read.csv("/Users/a123123/Downloads/GSE114007/GSE114007linchuang.csv",
                       stringsAsFactors = FALSE)
valid_ids <- intersect(colnames(valid_expr), valid_clin$ID)
valid_clin <- valid_clin[match(valid_ids, valid_clin$ID), , drop = FALSE]
valid_gene <- data.frame(
  Group = valid_clin$group,
  CYBA = as.numeric(valid_expr["CYBA", valid_ids]),
  SPP1 = as.numeric(valid_expr["SPP1", valid_ids])
)

p_train_gene <- make_gene_panel(train_gene, "Single-gene ROC: GSE57218", "C")
p_valid_gene <- make_gene_panel(valid_gene, "Single-gene ROC: GSE114007", "D")

gene_auc_results <- do.call(rbind, lapply(list(GSE57218 = train_gene, GSE114007 = valid_gene), function(dat) {
  do.call(rbind, lapply(c("CYBA", "SPP1"), function(gene) {
    ci <- stratified_auc_ci(dat$Group, dat[[gene]], B = 1000)
    data.frame(Gene = gene, AUC = ci["AUC"], Lower = ci["Lower"], Upper = ci["Upper"])
  }))
}))
gene_auc_results$Cohort <- rep(c("GSE57218", "GSE114007"), each = 2)
gene_auc_results <- gene_auc_results[, c("Cohort", "Gene", "AUC", "Lower", "Upper")]
write.csv(gene_auc_results, file.path(out_dir, "single_gene_auc_bootstrap.csv"), row.names = FALSE)

save_plot <- function(path, device, width = 10.5, height = 10.2, res = NULL) {
  if (device == "png") png(path, width = width, height = height, units = "in", res = res, bg = "white")
  if (device == "tiff") tiff(path, width = width, height = height, units = "in", res = res,
                              compression = "lzw", bg = "white")
  if (device == "pdf") cairo_pdf(path, width = width, height = height)
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(2, 2,
    widths = unit(c(1, 1), "null"), heights = unit(c(1, 1), "null"))))
  print(p_train, vp = viewport(layout.pos.row = 1, layout.pos.col = 1))
  print(p_valid, vp = viewport(layout.pos.row = 1, layout.pos.col = 2))
  print(p_train_gene, vp = viewport(layout.pos.row = 2, layout.pos.col = 1))
  print(p_valid_gene, vp = viewport(layout.pos.row = 2, layout.pos.col = 2))
  popViewport()
  dev.off()
}

base <- file.path(out_dir, "ROC_model_and_single_genes")
save_plot(paste0(base, ".png"), "png", res = 600)
save_plot(paste0(base, ".tiff"), "tiff", res = 600)
save_plot(paste0(base, ".pdf"), "pdf")

individual_panels <- list(
  "ROC_A_training_model.pdf" = p_train,
  "ROC_B_validation_model.pdf" = p_valid,
  "ROC_C_training_single_genes.pdf" = p_train_gene,
  "ROC_D_validation_single_genes.pdf" = p_valid_gene
)
for (file_name in names(individual_panels)) {
  ggsave(file.path(out_dir, file_name), individual_panels[[file_name]],
         width = 5.3, height = 5.3, device = cairo_pdf, bg = "white")
}
