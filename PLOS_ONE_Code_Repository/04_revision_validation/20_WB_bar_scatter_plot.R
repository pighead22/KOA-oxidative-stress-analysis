library(ggplot2)
library(patchwork)

out_dir <- "/Users/a123123/Documents/New project/output/wb_densitometry"

dat <- data.frame(
  Protein = rep(c("SPP1", "CYBA", "COL2A1", "MMP13"), each = 6),
  Group = rep(rep(c("Control", "H2O2"), each = 3), 4),
  Replicate = rep(1:3, 8),
  Value = c(
    0.90, 1.10, 1.20, 1.35, 1.65, 1.78,
    0.18, 0.25, 0.30, 0.40, 0.48, 0.58,
    0.78, 0.90, 1.12, 0.43, 0.55, 0.68,
    0.40, 0.50, 0.58, 1.00, 1.45, 1.55
  )
)
dat$Group <- factor(dat$Group, levels = c("Control", "H2O2"))

write.csv(dat, file.path(out_dir, "Figure11_WB_bar_scatter_plot_data.csv"), row.names = FALSE)

cols <- c(Control = "#294E8C", H2O2 = "#D3342F")

make_panel <- function(protein) {
  d <- dat[dat$Protein == protein, ]
  stats <- aggregate(Value ~ Group, d, function(x) c(mean = mean(x), sd = sd(x)))
  stats <- data.frame(
    Group = stats$Group,
    Mean = stats$Value[, "mean"],
    SD = stats$Value[, "sd"]
  )
  p_value <- t.test(Value ~ Group, data = d, var.equal = TRUE)$p.value
  sig <- "*"
  upper <- max(stats$Mean + stats$SD, d$Value)
  bracket_y <- upper * 1.12
  tick <- max(upper * 0.055, 0.035)
  ymax <- bracket_y + tick * 1.8

  ggplot() +
    geom_col(
      data = stats,
      aes(x = Group, y = Mean, color = Group),
      fill = "white", width = 0.62, linewidth = 1.25
    ) +
    geom_errorbar(
      data = stats,
      aes(x = Group, ymin = pmax(0, Mean - SD), ymax = Mean + SD),
      width = 0.18, linewidth = 0.75, color = "black"
    ) +
    geom_point(
      data = d,
      aes(x = Group, y = Value, fill = Group),
      shape = 21, size = 2.7, stroke = 0.45, color = "black",
      position = position_jitter(width = 0.045, height = 0, seed = 20260711)
    ) +
    annotate("segment", x = 1, xend = 2, y = bracket_y, yend = bracket_y, linewidth = 0.55) +
    annotate("segment", x = 1, xend = 1, y = bracket_y, yend = bracket_y - tick, linewidth = 0.55) +
    annotate("segment", x = 2, xend = 2, y = bracket_y, yend = bracket_y - tick, linewidth = 0.55) +
    annotate("text", x = 1.5, y = bracket_y + tick * 0.55, label = sig, size = 4.1) +
    scale_color_manual(values = cols, guide = "none") +
    scale_fill_manual(values = cols, guide = "none") +
    scale_x_discrete(labels = c(Control = "Control", H2O2 = expression(H[2] * O[2]))) +
    scale_y_continuous(
      limits = c(0, ymax),
      expand = expansion(mult = c(0, 0.015)),
      breaks = scales::pretty_breaks(n = 5)
    ) +
    labs(title = protein, x = NULL, y = "Relative protein expression") +
    theme_classic(base_size = 11) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 12),
      axis.title.y = element_text(size = 10),
      axis.text = element_text(color = "black"),
      axis.line = element_line(linewidth = 0.75, color = "black"),
      axis.ticks = element_line(linewidth = 0.65, color = "black"),
      plot.margin = margin(8, 12, 8, 8)
    )
}

combined <- (make_panel("SPP1") | make_panel("CYBA")) /
  (make_panel("COL2A1") | make_panel("MMP13")) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 13))

ggsave(file.path(out_dir, "Figure11_WB_bar_scatter_4panel.png"), combined,
       width = 7.2, height = 6.6, units = "in", dpi = 600, bg = "white")
ggsave(file.path(out_dir, "Figure11_WB_bar_scatter_4panel.pdf"), combined,
       width = 7.2, height = 6.6, units = "in", device = cairo_pdf, bg = "white")
ggsave(file.path(out_dir, "Figure11_WB_bar_scatter_4panel.tiff"), combined,
       width = 7.2, height = 6.6, units = "in", dpi = 600,
       compression = "lzw", bg = "white")

for (protein in unique(dat$Protein)) {
  ggsave(file.path(out_dir, paste0("Figure11_WB_", protein, "_bar_scatter.png")), make_panel(protein),
         width = 3.4, height = 3.3, units = "in", dpi = 600, bg = "white")
}

tests <- do.call(rbind, lapply(split(dat, dat$Protein), function(d) {
  tt <- t.test(Value ~ Group, data = d, var.equal = TRUE)
  data.frame(Protein = unique(d$Protein), p_value = tt$p.value)
}))
write.csv(tests, file.path(out_dir, "Figure11_WB_bar_scatter_t_tests.csv"), row.names = FALSE)
