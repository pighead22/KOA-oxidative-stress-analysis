set.seed(20260712)

suppressPackageStartupMessages({
  library(ggplot2)
  library(grid)
  library(rms)
})

out_dir <- file.path(getwd(), "output", "gse114007_corrected")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
genes <- c("CYBA", "SPP1")

cohort_z <- function(x) t(scale(t(x)))

# Reconstruct the training model used for the harmonized analysis.
train_expr <- as.matrix(read.csv(
  "/Users/a123123/Downloads/GSE57218/GSE57218data.csv",
  row.names = 1, check.names = FALSE
))
train_clin <- read.csv(
  "/Users/a123123/Downloads/GSE57218/GSE57218clinical.csv",
  stringsAsFactors = FALSE
)
train_ids <- intersect(colnames(train_expr), train_clin$ID)
train_clin <- train_clin[match(train_ids, train_clin$ID), , drop = FALSE]
train_z <- cohort_z(train_expr[genes, train_ids, drop = FALSE])
train_dat <- data.frame(
  group = as.integer(train_clin$group),
  CYBA = as.numeric(train_z["CYBA", ]),
  SPP1 = as.numeric(train_z["SPP1", ])
)

dd <- datadist(train_dat)
options(datadist = "dd")
fit_train <- lrm(group ~ CYBA + SPP1, data = train_dat, x = TRUE, y = TRUE)
set.seed(20260712)
cal_train <- calibrate(fit_train, method = "boot", B = 1000, m = 8)
train_curve <- data.frame(
  Predicted = cal_train[, "predy"],
  Apparent = pmin(pmax(cal_train[, "calibrated.orig"], 0), 1),
  Corrected = pmin(pmax(cal_train[, "calibrated.corrected"], 0), 1)
)

# External validation calibration with a stratified bootstrap confidence band.
pred <- read.csv(file.path(out_dir, "sample_predictions.csv"), stringsAsFactors = FALSE)
valid <- pred[pred$Cohort == "GSE114007", , drop = FALSE]
valid$y <- as.integer(valid$Group == "OA")
valid$p <- pmin(pmax(valid$Probability, 1e-8), 1 - 1e-8)
valid$lp <- qlogis(valid$p)

fit_external <- suppressWarnings(glm(y ~ lp, data = valid, family = binomial()))
grid_p <- seq(max(0.02, min(valid$p)), min(0.98, max(valid$p)), length.out = 100)
grid_lp <- qlogis(grid_p)
external_curve <- plogis(coef(fit_external)[1] + coef(fit_external)[2] * grid_lp)

i0 <- which(valid$y == 0)
i1 <- which(valid$y == 1)
boot_curves <- replicate(1000, {
  index <- c(sample(i0, length(i0), replace = TRUE),
             sample(i1, length(i1), replace = TRUE))
  d <- valid[index, , drop = FALSE]
  f <- suppressWarnings(glm(y ~ lp, data = d, family = binomial()))
  b <- coef(f)
  if (any(!is.finite(b))) return(rep(NA_real_, length(grid_lp)))
  plogis(b[1] + b[2] * grid_lp)
})
valid_curve <- data.frame(
  Predicted = grid_p,
  Observed = external_curve,
  Lower = apply(boot_curves, 1, quantile, probs = 0.025, na.rm = TRUE),
  Upper = apply(boot_curves, 1, quantile, probs = 0.975, na.rm = TRUE)
)

base_theme <- theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 12),
    axis.text = element_text(color = "black"),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.65),
    legend.position = c(0.67, 0.16),
    legend.title = element_blank(),
    plot.margin = margin(10, 12, 10, 12)
  )

train_long <- rbind(
  data.frame(Predicted = train_curve$Predicted, Observed = train_curve$Apparent,
             Curve = "Apparent"),
  data.frame(Predicted = train_curve$Predicted, Observed = train_curve$Corrected,
             Curve = "Bootstrap bias-corrected")
)
p_train <- ggplot(train_long, aes(Predicted, Observed, color = Curve, linetype = Curve)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, color = "grey45", linewidth = 0.7) +
  geom_line(linewidth = 1.0) +
  geom_rug(data = data.frame(Predicted = predict(fit_train, type = "fitted")),
           aes(x = Predicted), inherit.aes = FALSE, sides = "b", alpha = 0.35) +
  scale_color_manual(values = c(Apparent = "#285090", `Bootstrap bias-corrected` = "#D13A32")) +
  scale_linetype_manual(values = c(Apparent = 1, `Bootstrap bias-corrected` = 1)) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(title = "GSE57218 training cohort", x = "Predicted probability", y = "Observed probability") +
  base_theme

p_valid <- ggplot(valid_curve, aes(Predicted, Observed)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, color = "grey45", linewidth = 0.7) +
  geom_ribbon(aes(ymin = Lower, ymax = Upper), fill = "#D13A32", alpha = 0.18) +
  geom_line(color = "#D13A32", linewidth = 1.05) +
  geom_rug(data = valid, aes(x = p), inherit.aes = FALSE, sides = "b", alpha = 0.35) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(title = "GSE114007 external validation cohort",
       x = "Predicted probability", y = "Observed probability") +
  base_theme +
  theme(legend.position = "none")

draw_both <- function() {
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(1, 2)))
  print(p_train, vp = viewport(layout.pos.row = 1, layout.pos.col = 1))
  print(p_valid, vp = viewport(layout.pos.row = 1, layout.pos.col = 2))
  popViewport()
}

base <- file.path(out_dir, "Calibration_bootstrap_corrected_external_CI")
png(paste0(base, ".png"), width = 10.5, height = 5.3, units = "in", res = 600, bg = "white")
draw_both(); dev.off()
tiff(paste0(base, ".tiff"), width = 10.5, height = 5.3, units = "in", res = 600, bg = "white")
draw_both(); dev.off()
cairo_pdf(paste0(base, ".pdf"), width = 10.5, height = 5.3)
draw_both(); dev.off()

ggsave(file.path(out_dir, "Calibration_training_bootstrap_corrected.pdf"), p_train,
       width = 5.3, height = 5.3, device = cairo_pdf)
ggsave(file.path(out_dir, "Calibration_validation_external_CI.pdf"), p_valid,
       width = 5.3, height = 5.3, device = cairo_pdf)
