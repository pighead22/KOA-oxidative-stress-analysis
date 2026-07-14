set.seed(20260712)

out_dir <- file.path(getwd(), "output", "gse114007_corrected")
pred <- read.csv(file.path(out_dir, "sample_predictions.csv"), stringsAsFactors = FALSE)

calibration_estimates <- function(group, probability) {
  y <- as.integer(group == "OA")
  p <- pmin(pmax(probability, 1e-8), 1 - 1e-8)
  lp <- qlogis(p)

  intercept_fit <- suppressWarnings(glm(y ~ 1, offset = lp, family = binomial()))
  slope_fit <- suppressWarnings(glm(y ~ lp, family = binomial()))

  c(
    Intercept = unname(coef(intercept_fit)[1]),
    Slope = unname(coef(slope_fit)[2])
  )
}

stratified_bootstrap_calibration <- function(group, probability, B = 1000) {
  y <- as.integer(group == "OA")
  i0 <- which(y == 0)
  i1 <- which(y == 1)
  apparent <- calibration_estimates(group, probability)

  boot <- replicate(B, {
    index <- c(
      sample(i0, length(i0), replace = TRUE),
      sample(i1, length(i1), replace = TRUE)
    )
    calibration_estimates(group[index], probability[index])
  })

  result <- do.call(rbind, lapply(seq_along(apparent), function(i) {
    values <- boot[i, is.finite(boot[i, ])]
    data.frame(
      Metric = names(apparent)[i],
      Estimate = apparent[i],
      Lower = unname(quantile(values, 0.025)),
      Upper = unname(quantile(values, 0.975)),
      Successful_resamples = length(values)
    )
  }))
  rownames(result) <- NULL
  result
}

results <- do.call(rbind, lapply(unique(pred$Cohort), function(cohort) {
  d <- pred[pred$Cohort == cohort, , drop = FALSE]
  x <- stratified_bootstrap_calibration(d$Group, d$Probability, B = 1000)
  x$Cohort <- cohort
  x[, c("Cohort", "Metric", "Estimate", "Lower", "Upper", "Successful_resamples")]
}))

write.csv(results, file.path(out_dir, "calibration_intercept_slope_bootstrap.csv"), row.names = FALSE)
print(results)
