suppressPackageStartupMessages(library(ggplot2))

out_dir <- file.path(getwd(), "output", "gse114007_corrected")
d <- read.csv(file.path(out_dir, "diagnostic_metrics.csv"), stringsAsFactors = FALSE)

d$Metric <- factor(d$Metric,
                   levels = rev(c("Sensitivity", "Specificity", "PPV", "NPV")))
d$Cohort <- factor(d$Cohort,
                   levels = c("GSE57218", "GSE114007"),
                   labels = c("GSE57218 training cohort", "GSE114007 validation cohort"))
d$Label <- sprintf("%.1f%% (%.1f-%.1f%%)", d$estimate, d$lower, d$upper)

p <- ggplot(d, aes(estimate, Metric, color = Cohort)) +
  geom_errorbarh(aes(xmin = lower, xmax = upper),
                 position = position_dodge(width = 0.45),
                 height = 0.12, linewidth = 0.85) +
  geom_point(position = position_dodge(width = 0.45),
             size = 3.0, shape = 16) +
  geom_text(aes(x = 104, label = Label),
            position = position_dodge(width = 0.45),
            hjust = 0, size = 3.35, show.legend = FALSE) +
  scale_color_manual(values = c("#285090", "#D13A32")) +
  scale_x_continuous(limits = c(0, 145), breaks = seq(0, 100, 20),
                     labels = function(x) paste0(x, "%")) +
  labs(
    title = "Diagnostic performance at the prespecified probability threshold",
    subtitle = "Threshold = 0.908, selected in GSE57218 using the Youden index",
    x = "Estimate and exact 95% confidence interval",
    y = NULL,
    color = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 10.5, color = "grey30"),
    axis.text = element_text(color = "black"),
    axis.text.y = element_text(size = 11),
    legend.position = "top",
    legend.justification = "left",
    plot.margin = margin(10, 18, 10, 10)
  )

base <- file.path(out_dir, "Diagnostic_metrics_at_optimal_cutoff")
ggsave(paste0(base, ".png"), p, width = 9.3, height = 5.4, dpi = 600, bg = "white")
ggsave(paste0(base, ".pdf"), p, width = 9.3, height = 5.4, device = cairo_pdf, bg = "white")
ggsave(paste0(base, ".tiff"), p, width = 9.3, height = 5.4, dpi = 600,
       compression = "lzw", bg = "white")
