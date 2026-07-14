suppressPackageStartupMessages(library(ggplot2))

out_dir <- file.path(getwd(), "output", "gse114007_corrected")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

d <- data.frame(
  Cohort = factor(c("GSE57218 training cohort", "GSE114007 validation cohort"),
                  levels = rev(c("GSE57218 training cohort", "GSE114007 validation cohort"))),
  AUC = c(0.957, 0.825),
  Lower = c(0.883, 0.681),
  Upper = c(0.951, 0.936),
  Label = c("0.957 (0.883-0.951)", "0.825 (0.681-0.936)")
)

p <- ggplot(d, aes(AUC, Cohort)) +
  geom_vline(xintercept = 0.5, linetype = 2, color = "grey55", linewidth = 0.6) +
  geom_errorbarh(aes(xmin = Lower, xmax = Upper), height = 0.12,
                 linewidth = 0.9, color = "#303030") +
  geom_point(size = 3.4, shape = 21, stroke = 0.9,
             color = "#303030", fill = c("#D33F36", "#2C5794")) +
  geom_text(aes(x = 1.025, label = Label), hjust = 0, size = 4.0) +
  annotate("point", x = 0.937, y = 2.20, shape = 23, size = 3.2,
           stroke = 0.8, color = "#303030", fill = "white") +
  annotate("text", x = 0.937, y = 2.34,
           label = "Optimism-corrected AUC = 0.937", size = 3.6) +
  scale_x_continuous(breaks = seq(0.5, 1.0, 0.1)) +
  coord_cartesian(xlim = c(0.48, 1.16), clip = "off") +
  labs(x = "Area under the ROC curve (AUC)", y = NULL,
       title = "Diagnostic performance of the two-gene model",
       subtitle = "Points indicate AUCs; horizontal lines indicate 95% bootstrap confidence intervals") +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 10.5, color = "grey30"),
    axis.text.y = element_text(size = 11, color = "black"),
    axis.text.x = element_text(color = "black"),
    plot.margin = margin(12, 18, 10, 12)
  )

base <- file.path(out_dir, "AUC_bootstrap_summary")
ggsave(paste0(base, ".png"), p, width = 8.2, height = 4.5, dpi = 600, bg = "white")
ggsave(paste0(base, ".pdf"), p, width = 8.2, height = 4.5, device = cairo_pdf)
ggsave(paste0(base, ".tiff"), p, width = 8.2, height = 4.5, dpi = 600,
       compression = "lzw", bg = "white")
