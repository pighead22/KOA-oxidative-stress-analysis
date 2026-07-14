suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
})

obj <- readRDS("/Users/a123123/Downloads/singlefinal/7pbmc_celltype.rds")
DefaultAssay(obj) <- "RNA"

# GSE169454 contains three normal samples and four OA samples in this processed object.
obj$group_sensitivity <- ifelse(
  obj$orig.ident %in% c("GSM5203389", "GSM5203390", "GSM5203391"),
  "Normal",
  "OA"
)

oa <- subset(obj, subset = group_sensitivity == "OA")
oa$rare_status <- ifelse(
  oa$celltype.main %in% c("InFC", "InfC", "ProFC"),
  "InFC_ProFC",
  "Other_OA_chondrocytes"
)

outdir <- "/Users/a123123/Documents/New project/output/deg_sensitivity"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

capture.output(
  list(
    rare_status = table(oa$rare_status),
    sample_by_rare_status = table(oa$orig.ident, oa$rare_status)
  ),
  file = file.path(outdir, "InFC_ProFC_DEG_cell_counts.txt")
)

Idents(oa) <- "rare_status"
deg <- FindMarkers(
  oa,
  ident.1 = "InFC_ProFC",
  ident.2 = "Other_OA_chondrocytes",
  test.use = "wilcox",
  logfc.threshold = 0.25,
  min.pct = 0.10,
  only.pos = FALSE
)

deg$gene <- rownames(deg)
deg <- deg %>% arrange(p_val_adj, desc(abs(avg_log2FC)))
filtered <- deg %>% filter(p_val_adj < 0.05, abs(avg_log2FC) > 1)
up <- filtered %>% filter(avg_log2FC > 1)
down <- filtered %>% filter(avg_log2FC < -1)

write.csv(
  deg,
  file = file.path(outdir, "InFC_ProFC_vs_other_OA_chondrocytes_DEG_full_minpct0.10_logfc0.25.csv"),
  row.names = FALSE
)
write.csv(
  filtered,
  file = file.path(outdir, "InFC_ProFC_vs_other_OA_chondrocytes_DEG_filtered_padj0.05_logFC1.csv"),
  row.names = FALSE
)
write.csv(
  up,
  file = file.path(outdir, "InFC_ProFC_vs_other_OA_chondrocytes_DEG_up.csv"),
  row.names = FALSE
)
write.csv(
  down,
  file = file.path(outdir, "InFC_ProFC_vs_other_OA_chondrocytes_DEG_down.csv"),
  row.names = FALSE
)

summary_df <- data.frame(
  comparison = "InFC+ProFC vs other OA chondrocytes",
  rare_cells = sum(oa$rare_status == "InFC_ProFC"),
  other_oa_cells = sum(oa$rare_status == "Other_OA_chondrocytes"),
  deg_tested = nrow(deg),
  deg_filtered = nrow(filtered),
  deg_up = nrow(up),
  deg_down = nrow(down),
  findmarkers_filter = "min.pct = 0.10, logfc.threshold = 0.25",
  significance_cutoff = "p_val_adj < 0.05 and |avg_log2FC| > 1",
  stringsAsFactors = FALSE
)
write.csv(summary_df, file = file.path(outdir, "InFC_ProFC_DEG_summary.csv"), row.names = FALSE)

genes <- intersect(c("CYBA", "SPP1"), rownames(oa))
mat <- GetAssayData(oa, assay = "RNA", slot = "data")[genes, , drop = FALSE]
status <- oa$rare_status
targeted <- lapply(genes, function(g) {
  x <- as.numeric(mat[g, status == "InFC_ProFC"])
  y <- as.numeric(mat[g, status == "Other_OA_chondrocytes"])
  data.frame(
    gene = g,
    avg_log_expr_rare = mean(x),
    avg_log_expr_other = mean(y),
    log2FC_mean_logexpr = mean(x) - mean(y),
    pct_rare = mean(x > 0),
    pct_other = mean(y > 0),
    wilcox_p = wilcox.test(x, y)$p.value,
    stringsAsFactors = FALSE
  )
})
targeted <- do.call(rbind, targeted)
targeted$p_adj_bh <- p.adjust(targeted$wilcox_p, method = "BH")
write.csv(
  targeted,
  file = file.path(outdir, "CYBA_SPP1_targeted_expression_check.csv"),
  row.names = FALSE
)

print(summary_df)
print(head(up[, c("gene", "avg_log2FC", "pct.1", "pct.2", "p_val_adj")], 30))
print(targeted)
