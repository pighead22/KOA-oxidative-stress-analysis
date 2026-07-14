suppressPackageStartupMessages({
  library(ggplot2)
  library(grid)
})

input_file <- file.path(getwd(), "figure11A_qPCR_deltaCt.csv")
out_dir <- file.path(getwd(), "output", "figure11A_qPCR")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

d <- read.csv(input_file, stringsAsFactors = FALSE)
d$Group <- factor(d$Group, levels = c("Control", "H2O2"))
d$Gene <- factor(d$Gene, levels = c("CYBA", "SPP1", "MMP13", "COL2A1"))

# Display fold change relative to the mean DeltaCt of the control group.
control_means <- aggregate(DeltaCt ~ Gene, d[d$Group == "Control", ], mean)
names(control_means)[2] <- "Control_mean_DeltaCt"
d <- merge(d, control_means, by = "Gene", sort = FALSE)
d$DeltaDeltaCt <- d$DeltaCt - d$Control_mean_DeltaCt
d$Relative_expression <- 2^(-d$DeltaDeltaCt)

summary_df <- aggregate(Relative_expression ~ Gene + Group, d,
                        function(x) c(mean = mean(x), sd = sd(x)))
summary_df <- data.frame(
  Gene = summary_df$Gene,
  Group = summary_df$Group,
  Mean = summary_df$Relative_expression[, "mean"],
  SD = summary_df$Relative_expression[, "sd"]
)

# The same biological replicate number denotes matched experiments.
genes <- levels(d$Gene)
stats <- do.call(rbind, lapply(genes, function(g) {
  z <- d[d$Gene == g, ]
  control <- z$DeltaCt[z$Group == "Control"][order(z$Biological_replicate[z$Group == "Control"])]
  treated <- z$DeltaCt[z$Group == "H2O2"][order(z$Biological_replicate[z$Group == "H2O2"])]
  test <- t.test(control, treated, paired = TRUE)
  data.frame(Gene = g, P_value = unname(test$p.value))
}))

write.csv(d[order(d$Gene, d$Group, d$Biological_replicate), ],
          file.path(out_dir, "Figure11A_individual_qPCR_values.csv"), row.names = FALSE)
write.csv(summary_df, file.path(out_dir, "Figure11A_mean_SD.csv"), row.names = FALSE)
write.csv(stats, file.path(out_dir, "Figure11A_exact_p_values.csv"), row.names = FALSE)

summary_df$Gene <- factor(summary_df$Gene, levels = genes)
stats$Gene <- factor(stats$Gene, levels = genes)

plot_gene <- function(g) {
  dg <- d[d$Gene == g, ]
  sg <- summary_df[summary_df$Gene == g, ]
  pg <- stats$P_value[stats$Gene == g]
  ymax <- max(sg$Mean + sg$SD, dg$Relative_expression)
  bracket_y <- ymax + 0.16
  label_y <- bracket_y + 0.055

  ggplot() +
    geom_col(data = sg, aes(Group, Mean, color = Group), width = 0.62,
             fill = "white", linewidth = 0.65) +
    geom_errorbar(data = sg, aes(Group, ymin = Mean - SD, ymax = Mean + SD),
                  width = 0.16, linewidth = 0.45) +
    geom_line(data = dg, aes(Group, Relative_expression,
                             group = Biological_replicate),
              color = "grey75", linewidth = 0.35) +
    geom_point(data = dg, aes(Group, Relative_expression, color = Group,
                              group = Biological_replicate),
               position = position_jitter(width = 0.045, height = 0, seed = 123),
               size = 1.35, shape = 16) +
    annotate("segment", x = 1, xend = 2, y = bracket_y, yend = bracket_y,
             linewidth = 0.45) +
    annotate("segment", x = 1, xend = 1, y = bracket_y, yend = bracket_y - 0.045,
             linewidth = 0.45) +
    annotate("segment", x = 2, xend = 2, y = bracket_y, yend = bracket_y - 0.045,
             linewidth = 0.45) +
    annotate("text", x = 1.5, y = label_y,
             label = sprintf("italic(p) == %.4f", pg), parse = TRUE,
             family = "Arial", size = 8 / .pt) +
    scale_color_manual(values = c(Control = "#1F5AA6", H2O2 = "#D73A32"),
                       guide = "none") +
    scale_x_discrete(labels = c(Control = "Control", H2O2 = expression(H[2]*O[2]))) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.02)),
                       limits = c(0, label_y + 0.10)) +
    labs(title = g, x = NULL,
         y = expression(Relative~mRNA~expression~(2^{-Delta*Delta*C[t]}))) +
    theme_classic(base_family = "Arial", base_size = 8) +
    theme(
      plot.title = element_text(hjust = 0.5, size = 8, face = "plain"),
      axis.title.y = element_text(size = 8),
      axis.text = element_text(size = 8, color = "black"),
      axis.line = element_line(linewidth = 0.45),
      axis.ticks = element_line(linewidth = 0.45),
      plot.margin = margin(6, 8, 5, 6)
    )
}

plots <- lapply(genes, plot_gene)
layout <- grid.layout(2, 2)
draw_panel <- function() {
  grid.newpage()
  pushViewport(viewport(layout = layout))
  positions <- list(c(1, 1), c(1, 2), c(2, 1), c(2, 2))
  for (i in seq_along(plots)) {
    pos <- positions[[i]]
    print(plots[[i]], vp = viewport(layout.pos.row = pos[1], layout.pos.col = pos[2]))
  }
  upViewport()
  grid.text("A", x = unit(0.012, "npc"), y = unit(0.985, "npc"),
            just = c("left", "top"),
            gp = gpar(fontfamily = "Arial", fontsize = 8))
}

cairo_pdf(file.path(out_dir, "Figure11A_qPCR_mean_SD_points.pdf"),
          width = 6.7, height = 5.3, family = "Arial")
draw_panel()
dev.off()

png(file.path(out_dir, "Figure11A_qPCR_mean_SD_points.png"),
    width = 6.7, height = 5.3, units = "in", res = 600, type = "cairo")
draw_panel()
dev.off()

tiff(file.path(out_dir, "Figure11A_qPCR_mean_SD_points.tif"),
     width = 6.7, height = 5.3, units = "in", res = 600,
     compression = "lzw", type = "cairo")
draw_panel()
dev.off()

cat("Exact paired t-test P values based on DeltaCt:\n")
print(stats)
