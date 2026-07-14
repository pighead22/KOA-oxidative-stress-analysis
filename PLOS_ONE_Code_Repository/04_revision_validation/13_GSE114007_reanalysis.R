set.seed(20260712)

suppressPackageStartupMessages({
  library(edgeR)
  library(ggplot2)
})

out_dir <- file.path(getwd(), "output", "gse114007_corrected")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

train_expr_path <- "/Users/a123123/Downloads/GSE57218/GSE57218data.csv"
train_clin_path <- "/Users/a123123/Downloads/GSE57218/GSE57218clinical.csv"
valid_raw_path <- "/Users/a123123/Downloads/GSE114007/GSE114007_raw_counts.csv"
valid_log_path <- "/Users/a123123/Downloads/GSE57218/GSE114007log2.csv"
valid_clin_path <- "/Users/a123123/Downloads/GSE114007/GSE114007linchuang.csv"

genes <- c("CYBA", "SPP1")

read_gene_matrix <- function(path) {
  x <- read.csv(path, row.names = 1, check.names = FALSE)
  as.matrix(x)
}

align_samples <- function(expr_gene_by_sample, clinical, id_col = "ID") {
  stopifnot(!anyDuplicated(colnames(expr_gene_by_sample)))
  stopifnot(!anyDuplicated(clinical[[id_col]]))
  ids <- intersect(colnames(expr_gene_by_sample), as.character(clinical[[id_col]]))
  if (!length(ids)) stop("No common sample IDs")
  expr <- expr_gene_by_sample[, ids, drop = FALSE]
  clinical <- clinical[match(ids, clinical[[id_col]]), , drop = FALSE]
  stopifnot(identical(colnames(expr), as.character(clinical[[id_col]])))
  list(expr = expr, clinical = clinical)
}

cohort_z <- function(x) {
  z <- t(scale(t(x)))
  if (any(!is.finite(z))) stop("Non-finite values after cohort-wise z transformation")
  z
}

auc_value <- function(y, p) {
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  (sum(rank(p, ties.method = "average")[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

youden_cutoff <- function(y, p) {
  thresholds <- c(Inf, sort(unique(p), decreasing = TRUE), -Inf)
  values <- vapply(thresholds, function(z) {
    pred <- p >= z
    sensitivity <- mean(pred[y == 1])
    specificity <- mean(!pred[y == 0])
    c(youden = sensitivity + specificity - 1,
      sensitivity = sensitivity, specificity = specificity)
  }, numeric(3))
  i <- which.max(values["youden", ])
  c(threshold = thresholds[i], values[, i])
}

auc_boot_ci <- function(y, p, B = 1000) {
  vals <- replicate(B, {
    i0 <- sample(which(y == 0), sum(y == 0), replace = TRUE)
    i1 <- sample(which(y == 1), sum(y == 1), replace = TRUE)
    auc_value(y[c(i0, i1)], p[c(i0, i1)])
  })
  c(estimate = auc_value(y, p),
    lower = unname(quantile(vals, 0.025)),
    upper = unname(quantile(vals, 0.975)))
}

optimism_corrected_auc <- function(dat, formula, B = 1000) {
  original <- glm(formula, data = dat, family = binomial())
  apparent <- auc_value(dat$group, predict(original, type = "response"))
  optimism <- replicate(B, {
    idx <- sample(seq_len(nrow(dat)), nrow(dat), replace = TRUE)
    boot <- dat[idx, , drop = FALSE]
    if (length(unique(boot$group)) < 2) return(NA_real_)
    fit <- try(glm(formula, data = boot, family = binomial()), silent = TRUE)
    if (inherits(fit, "try-error")) return(NA_real_)
    a_boot <- try(auc_value(boot$group, predict(fit, type = "response")), silent = TRUE)
    a_test <- try(auc_value(dat$group, predict(fit, newdata = dat, type = "response")), silent = TRUE)
    if (inherits(a_boot, "try-error") || inherits(a_test, "try-error")) NA_real_ else a_boot - a_test
  })
  optimism <- optimism[is.finite(optimism)]
  c(apparent = apparent, corrected = apparent - mean(optimism), mean_optimism = mean(optimism), successful = length(optimism))
}

metric_ci <- function(y, pred) {
  tp <- sum(pred == 1 & y == 1); fn <- sum(pred == 0 & y == 1)
  tn <- sum(pred == 0 & y == 0); fp <- sum(pred == 1 & y == 0)
  one <- function(x, n) {
    ci <- binom.test(x, n)$conf.int
    c(estimate = x / n, lower = ci[1], upper = ci[2])
  }
  rbind(Sensitivity = one(tp, tp + fn), Specificity = one(tn, tn + fp),
        PPV = one(tp, tp + fp), NPV = one(tn, tn + fn))
}

calibration_points <- function(y, p, cohort, bins = 5) {
  breaks <- unique(quantile(p, probs = seq(0, 1, length.out = bins + 1), na.rm = TRUE))
  if (length(breaks) < 3) breaks <- pretty(range(p), n = bins)
  g <- cut(p, breaks = breaks, include.lowest = TRUE, labels = FALSE)
  d <- aggregate(cbind(predicted = p, observed = y), list(bin = g), mean)
  d$cohort <- cohort
  d
}

# Training data: GEO processed Illumina values (RSN plus VST), already gene-level.
train_expr <- read_gene_matrix(train_expr_path)
train_clin <- read.csv(train_clin_path, stringsAsFactors = FALSE)
train <- align_samples(train_expr[genes, , drop = FALSE], train_clin)
train_y <- as.integer(as.character(train$clinical$group))
stopifnot(all(train_y %in% 0:1))

# Validation data: HTSeq gene-level counts. GEO specifies CPM with TMM normalization.
valid_raw <- read_gene_matrix(valid_raw_path)
valid_log_old <- read_gene_matrix(valid_log_path)
valid_clin <- read.csv(valid_clin_path, stringsAsFactors = FALSE)
valid <- align_samples(valid_raw, valid_clin)
valid_y <- ifelse(valid$clinical$group == "OA", 1L, 0L)
stopifnot(all(valid$clinical$group %in% c("Normal", "OA")))

# Verify the old file's transformation exactly.
old_aligned <- valid_log_old[rownames(valid$expr), colnames(valid$expr), drop = FALSE]
old_log_max_abs_diff <- max(abs(old_aligned - log2(valid$expr + 1)))

dge <- DGEList(counts = valid$expr)
dge <- calcNormFactors(dge, method = "TMM")
valid_tmm_logcpm <- cpm(dge, log = TRUE, prior.count = 1)

# Cross-platform harmonization: z-transform each gene within each cohort, without using outcomes.
train_z <- cohort_z(train$expr)
valid_z <- cohort_z(valid_tmm_logcpm[genes, , drop = FALSE])
df_train <- data.frame(t(train_z), group = train_y, check.names = FALSE)
df_valid <- data.frame(t(valid_z), group = valid_y, check.names = FALSE)

fit <- glm(group ~ CYBA + SPP1, data = df_train, family = binomial())
p_train <- predict(fit, type = "response")
p_valid <- predict(fit, newdata = df_valid, type = "response")

best <- youden_cutoff(train_y, p_train)
threshold <- unname(best["threshold"])

auc_train <- auc_boot_ci(train_y, p_train, 1000)
auc_valid <- auc_boot_ci(valid_y, p_valid, 1000)
auc_corrected <- optimism_corrected_auc(df_train, group ~ CYBA + SPP1, 1000)
metrics_train <- metric_ci(train_y, as.integer(p_train >= threshold))
metrics_valid <- metric_ci(valid_y, as.integer(p_valid >= threshold))

metrics <- rbind(
  data.frame(Cohort = "GSE57218", Metric = rownames(metrics_train), metrics_train, row.names = NULL),
  data.frame(Cohort = "GSE114007", Metric = rownames(metrics_valid), metrics_valid, row.names = NULL)
)
metrics[, c("estimate", "lower", "upper")] <- 100 * metrics[, c("estimate", "lower", "upper")]

auc_table <- rbind(
  data.frame(Cohort = "GSE57218", AUC = auc_train["estimate"], Lower = auc_train["lower"], Upper = auc_train["upper"],
             Bootstrap_corrected_AUC = auc_corrected["corrected"]),
  data.frame(Cohort = "GSE114007", AUC = auc_valid["estimate"], Lower = auc_valid["lower"], Upper = auc_valid["upper"],
             Bootstrap_corrected_AUC = NA_real_)
)

predictions <- rbind(
  data.frame(Cohort = "GSE57218", ID = colnames(train_z), Group = ifelse(train_y == 1, "OA", "Normal"), Probability = p_train),
  data.frame(Cohort = "GSE114007", ID = colnames(valid_z), Group = ifelse(valid_y == 1, "OA", "Normal"), Probability = p_valid)
)

write.csv(valid_tmm_logcpm, file.path(out_dir, "GSE114007_TMM_logCPM.csv"))
write.csv(predictions, file.path(out_dir, "sample_predictions.csv"), row.names = FALSE)
write.csv(metrics, file.path(out_dir, "diagnostic_metrics.csv"), row.names = FALSE)
write.csv(auc_table, file.path(out_dir, "auc_results.csv"), row.names = FALSE)
write.csv(data.frame(threshold = threshold), file.path(out_dir, "training_youden_threshold.csv"), row.names = FALSE)

cal <- rbind(calibration_points(train_y, p_train, "GSE57218"),
             calibration_points(valid_y, p_valid, "GSE114007"))
p_cal <- ggplot(cal, aes(predicted, observed, color = cohort)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, color = "grey45") +
  geom_line(linewidth = 0.8) + geom_point(size = 2.3) +
  facet_wrap(~cohort) + coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  scale_color_manual(values = c(GSE57218 = "#285090", GSE114007 = "#D13A32"), guide = "none") +
  labs(x = "Predicted probability", y = "Observed probability") +
  theme_classic(base_size = 12)
ggsave(file.path(out_dir, "calibration_corrected.png"), p_cal, width = 8, height = 4, dpi = 600)
ggsave(file.path(out_dir, "calibration_corrected.pdf"), p_cal, width = 8, height = 4)

audit <- data.frame(
  Item = c("Old GSE114007 file transformation", "GSE114007 duplicate gene symbols",
           "Training duplicate gene handling for SPP1", "CYBA probes in training matrix",
           "Validation sample-label alignment", "Cross-platform harmonization"),
  Finding = c(sprintf("Exactly log2(raw count + 1); max absolute difference %.3g", old_log_max_abs_diff),
              as.character(sum(duplicated(rownames(valid$expr)))),
              "Two platform probes; final matrix retains ILMN_2374449 globally",
              "One platform probe: ILMN_1744604",
              "Reordered by exact ID matching and verified with identical()",
              "GSE114007 TMM logCPM; both cohorts gene-wise cohort z transformation")
)
write.csv(audit, file.path(out_dir, "preprocessing_audit.csv"), row.names = FALSE)

cat("Output:", out_dir, "\n")
cat("Old log file max abs difference from log2(raw+1):", old_log_max_abs_diff, "\n")
cat("Youden threshold:", threshold, "\n")
print(auc_table)
print(metrics)
print(auc_corrected)
