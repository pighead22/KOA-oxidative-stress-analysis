.libPaths(c("/Users/a123123/Library/R/arm64/4.4/library", .libPaths()))
suppressPackageStartupMessages({
  library(pROC)
  library(ggplot2)
  library(patchwork)
})

set.seed(20260712)
B <- 100L
out_dir <- "/Users/a123123/Documents/New project/output/diagnostic_model_validation"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

auc_manual <- function(y, p) {
  if (length(unique(y)) < 2L) return(NA_real_)
  r <- rank(p, ties.method = "average")
  n1 <- sum(y == 1L); n0 <- sum(y == 0L)
  (sum(r[y == 1L]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

load_cohort <- function(expr_file, group_file, cohort) {
  expr <- read.csv(expr_file, row.names = 1, check.names = FALSE)
  grp <- read.csv(group_file, check.names = FALSE)
  stopifnot(all(c("SPP1", "CYBA") %in% rownames(expr)))
  idx <- match(grp$ID, colnames(expr))
  if (anyNA(idx)) stop("Unmatched sample IDs in ", cohort)
  x <- data.frame(t(expr[c("SPP1", "CYBA"), idx]), check.names = FALSE)
  rownames(x) <- grp$ID
  x$y <- if (is.numeric(grp$group)) as.integer(grp$group) else as.integer(toupper(grp$group) == "OA")
  x$ID <- grp$ID
  x$Cohort <- cohort
  x
}

train <- load_cohort(
  "/Users/a123123/Downloads/GSE57218/GSE57218data.csv",
  "/Users/a123123/Downloads/GSE57218/GSE57218clinical.csv",
  "Training: GSE57218"
)
valid1 <- load_cohort(
  "/Users/a123123/Downloads/GSE57218/GSE114007log2.csv",
  "/Users/a123123/Downloads/GSE114007/GSE114007linchuang.csv",
  "Validation 1: GSE114007"
)
valid2 <- load_cohort(
  "/Users/a123123/Downloads/GSE57218/GSE117999.csv",
  "/Users/a123123/Downloads/GSE57218/GSE11799group.csv",
  "Validation 2: GSE117999"
)

model <- glm(y ~ SPP1 + CYBA, data = train, family = binomial())
train$pred <- predict(model, type = "response")
valid1$pred <- predict(model, newdata = valid1, type = "response")
valid2$pred <- predict(model, newdata = valid2, type = "response")

apparent_auc <- auc_manual(train$y, train$pred)
optimism <- rep(NA_real_, B)
boot_auc <- rep(NA_real_, B)
test_auc <- rep(NA_real_, B)

for (b in seq_len(B)) {
  idx <- sample.int(nrow(train), replace = TRUE)
  db <- train[idx, ]
  if (length(unique(db$y)) < 2L) next
  mb <- suppressWarnings(glm(y ~ SPP1 + CYBA, data = db, family = binomial()))
  pb <- suppressWarnings(predict(mb, newdata = db, type = "response"))
  po <- suppressWarnings(predict(mb, newdata = train, type = "response"))
  if (any(!is.finite(pb)) || any(!is.finite(po))) next
  boot_auc[b] <- auc_manual(db$y, pb)
  test_auc[b] <- auc_manual(train$y, po)
  optimism[b] <- boot_auc[b] - test_auc[b]
}

optimism <- optimism[is.finite(optimism)]
corrected_auc <- apparent_auc - mean(optimism)
corrected_dist <- pmin(1, pmax(0, apparent_auc - optimism))
corrected_ci <- quantile(corrected_dist, c(0.025, 0.975), na.rm = TRUE)

auc_ci <- function(y, p) {
  r <- roc(y, p, quiet = TRUE, direction = "<")
  ci <- ci.auc(r, method = "delong")
  c(AUC = as.numeric(auc(r)), Lower = as.numeric(ci[1]), Upper = as.numeric(ci[3]))
}

v1_auc <- auc_ci(valid1$y, valid1$pred)
v2_auc <- auc_ci(valid2$y, valid2$pred)
auc_rows <- rbind(
  data.frame(Cohort = "Training: GSE57218", Method = "Apparent", AUC = apparent_auc,
             Lower95 = as.numeric(ci.auc(roc(train$y, train$pred, quiet = TRUE, direction = "<"), method = "delong")[1]),
             Upper95 = as.numeric(ci.auc(roc(train$y, train$pred, quiet = TRUE, direction = "<"), method = "delong")[3])),
  data.frame(Cohort = "Training: GSE57218", Method = paste0("Optimism-corrected bootstrap (B=", length(optimism), ")"),
             AUC = corrected_auc, Lower95 = corrected_ci[1], Upper95 = corrected_ci[2]),
  data.frame(Cohort = "Validation 1: GSE114007", Method = "External validation (DeLong CI)",
             AUC = v1_auc["AUC"], Lower95 = v1_auc["Lower"], Upper95 = v1_auc["Upper"]),
  data.frame(Cohort = "Validation 2: GSE117999", Method = "Additional external validation (DeLong CI)",
             AUC = v2_auc["AUC"], Lower95 = v2_auc["Lower"], Upper95 = v2_auc["Upper"])
)
write.csv(auc_rows, file.path(out_dir, "AUC_with_uncertainty.csv"), row.names = FALSE)

roc_train <- roc(train$y, train$pred, quiet = TRUE, direction = "<")
best <- coords(roc_train, x = "best", best.method = "youden", transpose = FALSE,
               ret = c("threshold", "sensitivity", "specificity"))
train_threshold <- as.numeric(best$threshold)

binom_ci <- function(x, n) {
  if (n == 0) return(c(NA_real_, NA_real_))
  unname(binom.test(x, n)$conf.int)
}

metric_rows <- list()
add_metrics <- function(d, threshold, cohort, threshold_source) {
  cls <- as.integer(d$pred >= threshold)
  tp <- sum(cls == 1 & d$y == 1); fn <- sum(cls == 0 & d$y == 1)
  tn <- sum(cls == 0 & d$y == 0); fp <- sum(cls == 1 & d$y == 0)
  defs <- list(Sensitivity = c(tp, tp + fn), Specificity = c(tn, tn + fp),
               PPV = c(tp, tp + fp), NPV = c(tn, tn + fn))
  do.call(rbind, lapply(names(defs), function(m) {
    x <- defs[[m]][1]; n <- defs[[m]][2]; ci <- binom_ci(x, n)
    data.frame(Cohort = cohort, ThresholdSource = threshold_source, Threshold = threshold,
               Metric = m, Numerator = x, Denominator = n,
               Estimate = ifelse(n > 0, x / n, NA_real_), Lower95 = ci[1], Upper95 = ci[2])
  }))
}

metric_rows[[1]] <- add_metrics(train, train_threshold, "Training: GSE57218", "Training Youden")
metric_rows[[2]] <- add_metrics(valid1, train_threshold, "Validation 1: GSE114007", "Training Youden applied externally")
metric_rows[[3]] <- add_metrics(valid2, train_threshold, "Validation 2: GSE117999", "Training Youden applied externally")

for (i in seq_along(list(valid1, valid2))) {
  d <- list(valid1, valid2)[[i]]
  nm <- c("Validation 1: GSE114007", "Validation 2: GSE117999")[i]
  rv <- roc(d$y, d$pred, quiet = TRUE, direction = "<")
  th <- as.numeric(coords(rv, "best", best.method = "youden", transpose = FALSE, ret = "threshold")$threshold)[1]
  metric_rows[[length(metric_rows) + 1]] <- add_metrics(d, th, nm, "Cohort-specific Youden (descriptive only)")
}
metrics <- do.call(rbind, metric_rows)
write.csv(metrics, file.path(out_dir, "Optimal_cutoff_performance_with_95CI.csv"), row.names = FALSE)

calibration_summary <- function(d) {
  eps <- 1e-6
  lp <- qlogis(pmin(1 - eps, pmax(eps, d$pred)))
  intercept_fit <- suppressWarnings(glm(d$y ~ 1 + offset(lp), family = binomial()))
  slope_fit <- suppressWarnings(glm(d$y ~ lp, family = binomial()))
  data.frame(
    Cohort = unique(d$Cohort),
    CalibrationIntercept = unname(coef(intercept_fit)[1]),
    CalibrationSlope = unname(coef(slope_fit)[2]),
    BrierScore = mean((d$y - d$pred)^2),
    PredictedProbabilityMin = min(d$pred),
    PredictedProbabilityMax = max(d$pred)
  )
}
cal_summary <- do.call(rbind, lapply(list(train, valid1, valid2), calibration_summary))
write.csv(cal_summary, file.path(out_dir, "Calibration_summary.csv"), row.names = FALSE)

grouped_calibration <- function(d, groups = 5L) {
  ord <- order(d$pred)
  bin <- rep(seq_len(groups), length.out = nrow(d))
  bin_assigned <- integer(nrow(d)); bin_assigned[ord] <- bin
  pieces <- split(seq_len(nrow(d)), bin_assigned)
  do.call(rbind, lapply(pieces, function(ii) {
    events <- sum(d$y[ii]); n <- length(ii); ci <- binom_ci(events, n)
    data.frame(Cohort = unique(d$Cohort), MeanPredicted = mean(d$pred[ii]),
               Observed = events / n, Lower95 = ci[1], Upper95 = ci[2], n = n)
  }))
}
cal_points <- do.call(rbind, lapply(list(train, valid1, valid2), grouped_calibration))
write.csv(cal_points, file.path(out_dir, "Calibration_grouped_points.csv"), row.names = FALSE)

cal_plot <- ggplot(cal_points, aes(MeanPredicted, Observed)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, color = "grey55") +
  geom_errorbar(aes(ymin = Lower95, ymax = Upper95), width = 0.018, linewidth = 0.55) +
  geom_line(linewidth = 0.75, color = "#2C5A9E") +
  geom_point(size = 2.4, shape = 21, fill = "white", stroke = 0.8, color = "#2C5A9E") +
  facet_wrap(~Cohort, nrow = 1) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
  labs(x = "Mean predicted probability", y = "Observed OA proportion") +
  theme_classic(base_size = 10) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
        axis.text = element_text(color = "black"), panel.spacing = grid::unit(1.1, "cm"))
ggsave(file.path(out_dir, "Calibration_observed_vs_predicted.png"), cal_plot,
       width = 10.5, height = 3.8, dpi = 600, bg = "white")
ggsave(file.path(out_dir, "Calibration_observed_vs_predicted.pdf"), cal_plot,
       width = 10.5, height = 3.8, device = cairo_pdf, bg = "white")

predictions <- rbind(
  train[, c("ID", "Cohort", "y", "SPP1", "CYBA", "pred")],
  valid1[, c("ID", "Cohort", "y", "SPP1", "CYBA", "pred")],
  valid2[, c("ID", "Cohort", "y", "SPP1", "CYBA", "pred")]
)
write.csv(predictions, file.path(out_dir, "Individual_predictions.csv"), row.names = FALSE)
write.csv(data.frame(Optimism = optimism, CorrectedAUC = corrected_dist),
          file.path(out_dir, "Bootstrap_AUC_optimism_distribution.csv"), row.names = FALSE)

capture.output(summary(model), file = file.path(out_dir, "Model_summary.txt"))
cat("Apparent AUC:", apparent_auc, "\n")
cat("Optimism-corrected AUC:", corrected_auc, "95% CI", corrected_ci, "\n")
cat("Training threshold:", train_threshold, "\n")
print(auc_rows)
print(cal_summary)
