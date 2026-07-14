library(ggplot2)

out_dir <- "/Users/a123123/Documents/New project/output/diagnostic_model_validation"
cal <- read.csv(file.path(out_dir, "Calibration_grouped_points.csv"), check.names = FALSE)
cal <- cal[cal$Cohort %in% c("Training: GSE57218", "Validation 1: GSE114007"), ]

labels <- c(
  "Training: GSE57218" = "Training: GSE57218\nCorrected AUC 0.939 (95% CI 0.749-0.980)",
  "Validation 1: GSE114007" = "Validation: GSE114007\nAUC 0.892 (95% CI 0.778-0.972)"
)
cal$Cohort <- factor(cal$Cohort, levels = names(labels))

p <- ggplot(cal, aes(x = MeanPredicted, y = Observed)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2,
              linewidth = 0.65, color = "grey55") +
  geom_errorbar(aes(ymin = Lower95, ymax = Upper95),
                width = 0.018, linewidth = 0.65, color = "#1F1F1F") +
  geom_line(linewidth = 0.9, color = "#2C5A9E") +
  geom_point(shape = 21, size = 3.2, stroke = 0.9,
             fill = "white", color = "#2C5A9E") +
  facet_wrap(~Cohort, nrow = 1, labeller = as_labeller(labels)) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
  scale_x_continuous(breaks = seq(0, 1, 0.2)) +
  scale_y_continuous(breaks = seq(0, 1, 0.2)) +
  labs(
    x = "Mean predicted probability",
    y = "Observed OA proportion",
    title = "Calibration of the CYBA-SPP1 diagnostic model",
    subtitle = "Circles represent grouped observations; error bars indicate exact 95% confidence intervals",
    caption = "The dashed diagonal represents perfect calibration."
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 13),
    plot.subtitle = element_text(size = 10, color = "grey25"),
    plot.caption = element_text(hjust = 0, size = 9, color = "grey30"),
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 9.5, lineheight = 1.15),
    axis.text = element_text(color = "black"),
    panel.spacing = grid::unit(1.3, "cm"),
    plot.margin = margin(10, 15, 10, 10)
  )

ggsave(file.path(out_dir, "Calibration_training_GSE114007.png"), p,
       width = 8.4, height = 4.7, units = "in", dpi = 600, bg = "white")
ggsave(file.path(out_dir, "Calibration_training_GSE114007.pdf"), p,
       width = 8.4, height = 4.7, units = "in", device = cairo_pdf, bg = "white")
ggsave(file.path(out_dir, "Calibration_training_GSE114007.tiff"), p,
       width = 8.4, height = 4.7, units = "in", dpi = 600,
       compression = "lzw", bg = "white")
