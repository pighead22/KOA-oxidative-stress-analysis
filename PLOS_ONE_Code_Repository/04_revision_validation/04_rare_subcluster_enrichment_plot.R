suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(patchwork)
})

base_dir <- "/Users/a123123/Documents/New project/output/deg_sensitivity/enrichment"
out_dir <- "/Users/a123123/Documents/New project/output/deg_sensitivity/enrichment/reference_style"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

go_file <- file.path(base_dir, "InFC_ProFC_up_DEG_GO_enrichment.csv")
kegg_file <- file.path(base_dir, "InFC_ProFC_up_DEG_KEGG_enrichment.csv")

go <- read.csv(go_file, check.names = FALSE)
kegg <- read.csv(kegg_file, check.names = FALSE)

ratio_to_num <- function(x) {
  vapply(strsplit(as.character(x), "/"), function(z) {
    as.numeric(z[1]) / as.numeric(z[2])
  }, numeric(1))
}

go_plot_df <- go %>%
  filter(!is.na(pvalue), pvalue < 0.05, ONTOLOGY %in% c("BP", "CC", "MF")) %>%
  mutate(GeneRatioNum = ratio_to_num(GeneRatio)) %>%
  group_by(ONTOLOGY) %>%
  arrange(pvalue, .by_group = TRUE) %>%
  slice_head(n = 10) %>%
  ungroup() %>%
  mutate(
    ONTOLOGY = factor(ONTOLOGY, levels = c("BP", "CC", "MF")),
    Description = factor(Description, levels = rev(unique(Description)))
  )

kegg_plot_df <- kegg %>%
  filter(!is.na(pvalue), pvalue < 0.05) %>%
  mutate(GeneRatioNum = ratio_to_num(GeneRatio)) %>%
  arrange(pvalue) %>%
  slice_head(n = 20) %>%
  mutate(Description = factor(Description, levels = rev(Description)))

theme_ref <- theme_bw(base_size = 8) +
  theme(
    panel.grid.major = element_line(color = "grey88", linewidth = 0.35),
    panel.grid.minor = element_line(color = "grey93", linewidth = 0.25),
    axis.text.y = element_text(size = 6, color = "black"),
    axis.text.x = element_text(size = 7, color = "black"),
    axis.title = element_text(size = 7),
    plot.title = element_text(size = 11, face = "bold", hjust = 0.5),
    legend.title = element_text(size = 6),
    legend.text = element_text(size = 6),
    strip.text.y = element_text(size = 7),
    strip.background = element_rect(fill = "grey85", color = "black", linewidth = 0.3),
    plot.margin = margin(5, 5, 5, 5)
  )

p_go <- ggplot(go_plot_df, aes(x = GeneRatioNum, y = Description)) +
  geom_point(aes(size = Count, fill = pvalue), shape = 21, color = 'black', alpha = 0.95, stroke = 0.35) +
  facet_grid(ONTOLOGY ~ ., scales = "free_y", space = "free_y") +
  scale_fill_gradient(
    low = "#df4b45",
    high = "#4a90c2",
    name = "pvalue",
    guide = guide_colorbar(reverse = TRUE, barheight = unit(22, "mm"))
  ) +
  scale_size_continuous(name = "Count", range = c(2.0, 5.2), breaks = c(20, 40, 60)) +
  labs(title = "InFC+ProFC  GO", x = "GeneRatio", y = NULL) +
  theme_ref

p_kegg <- ggplot(kegg_plot_df, aes(x = GeneRatioNum, y = Description)) +
  geom_point(aes(size = Count, fill = pvalue), shape = 21, color = 'black', alpha = 0.95, stroke = 0.35) +
  scale_fill_gradient(
    low = "#df4b45",
    high = "#4a90c2",
    name = "pvalue",
    guide = guide_colorbar(reverse = TRUE, barheight = unit(22, "mm"))
  ) +
  scale_size_continuous(name = "Count", range = c(2.0, 5.2), breaks = c(5, 10, 15, 20)) +
  labs(title = "InFC+ProFC  KEGG", x = "GeneRatio", y = NULL) +
  theme_ref

combined <- p_go + p_kegg + plot_layout(widths = c(1.12, 1))

ggsave(file.path(out_dir, "InFC_ProFC_GO_KEGG_reference_style.pdf"), combined, width = 14, height = 5.2)
ggsave(file.path(out_dir, "InFC_ProFC_GO_KEGG_reference_style.png"), combined, width = 14, height = 5.2, dpi = 600)
ggsave(file.path(out_dir, "InFC_ProFC_GO_reference_style.pdf"), p_go, width = 7, height = 5.2)
ggsave(file.path(out_dir, "InFC_ProFC_GO_reference_style.png"), p_go, width = 7, height = 5.2, dpi = 600)
ggsave(file.path(out_dir, "InFC_ProFC_KEGG_reference_style.pdf"), p_kegg, width = 6.4, height = 5.2)
ggsave(file.path(out_dir, "InFC_ProFC_KEGG_reference_style.png"), p_kegg, width = 6.4, height = 5.2, dpi = 600)

write.csv(go_plot_df, file.path(out_dir, "InFC_ProFC_GO_reference_style_terms.csv"), row.names = FALSE)
write.csv(kegg_plot_df, file.path(out_dir, "InFC_ProFC_KEGG_reference_style_terms.csv"), row.names = FALSE)

cat("Saved reference-style plots to:", out_dir, "\n")
