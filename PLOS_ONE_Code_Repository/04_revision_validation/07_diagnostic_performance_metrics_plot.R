library(ggplot2)

out_dir <- "/Users/a123123/Documents/New project/output/diagnostic_model_validation"

d <- data.frame(
  Cohort = rep(c("Training: GSE57218", "Validation: GSE114007"), each = 4),
  Metric = rep(c("Sensitivity", "Specificity", "PPV", "NPV"), 2),
  Estimate = c(0.848, 1.000, 1.000, 0.883, 0.750, 0.889, 0.882, 0.762),
  Lower = c(0.681, 0.590, 0.877, 0.557, 0.509, 0.653, 0.636, 0.528),
  Upper = c(0.949, 1.000, 1.000, 0.908, 0.913, 0.986, 0.985, 0.918)
)
d$Metric <- factor(d$Metric, levels = rev(c("Sensitivity", "Specificity", "PPV", "NPV")))
d$Cohort <- factor(d$Cohort, levels = c("Training: GSE57218", "Validation: GSE114007"))
d$Label <- sprintf("%.1f%% (%.1f-%.1f)", 100*d$Estimate, 100*d$Lower, 100*d$Upper)

write.csv(d, file.path(out_dir, "Diagnostic_performance_plot_data.csv"), row.names = FALSE)

p <- ggplot(d, aes(x = Estimate, y = Metric)) +
  geom_vline(xintercept = 0.5, linetype = 2, linewidth = 0.45, color = "grey65") +
  geom_errorbarh(aes(xmin = Lower, xmax = Upper), height = 0.16,
                 linewidth = 0.75, color = "#1F1F1F") +
  geom_point(shape = 21, size = 3.4, stroke = 0.8,
             fill = "#2C5A9E", color = "#1F1F1F") +
  geom_text(aes(x = 1.04, label = Label), hjust = 0, size = 3.25, color = "black") +
  facet_wrap(~Cohort, nrow = 1) +
  scale_x_continuous(
    limits = c(0, 1.42),
    breaks = seq(0, 1, by = 0.2),
    labels = function(x) paste0(round(100*x), "%"),
    expand = expansion(mult = c(0.01, 0))
  ) +
  labs(
    x = "Performance estimate",
    y = NULL,
    title = "Diagnostic performance at the Youden index-derived cutoffs",
    subtitle = "Points indicate estimates; horizontal lines indicate exact 95% confidence intervals",
    caption = paste0(
      "Training cutoff = 0.905. GSE114007 cohort-specific cutoff = 0.000195 (descriptive). ",
      "GSE114007 AUC = 0.892 (95% CI, 0.792-0.991)."
    )
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 13),
    plot.subtitle = element_text(size = 10, color = "grey25"),
    plot.caption = element_text(hjust = 0, size = 8.5, color = "grey25"),
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 11),
    axis.text = element_text(color = "black"),
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    panel.spacing = grid::unit(1.0, "cm"),
    plot.margin = margin(10, 15, 10, 10)
  )

ggsave(file.path(out_dir, "Diagnostic_performance_forest_plot.png"), p,
       width = 10.2, height = 4.8, units = "in", dpi = 600, bg = "white")
ggsave(file.path(out_dir, "Diagnostic_performance_forest_plot.pdf"), p,
       width = 10.2, height = 4.8, units = "in", device = cairo_pdf, bg = "white")
ggsave(file.path(out_dir, "Diagnostic_performance_forest_plot.tiff"), p,
       width = 10.2, height = 4.8, units = "in", dpi = 600,
       compression = "lzw", bg = "white")
