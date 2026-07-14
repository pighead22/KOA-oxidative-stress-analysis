suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(enrichplot)
  library(ggplot2)
})

outdir <- "/Users/a123123/Documents/New project/output/deg_sensitivity/enrichment"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

run_enrichment <- function(input_file, prefix, kegg_cutoff = 0.05) {
  deg <- read.csv(input_file, check.names = FALSE)
  genes <- unique(deg$gene)
  mapped <- bitr(genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
  write.csv(mapped, file = file.path(outdir, paste0(prefix, "_gene_symbol_to_entrez.csv")), row.names = FALSE)

  if (nrow(mapped) < 5) {
    writeLines(
      paste("Too few mapped genes for robust enrichment:", nrow(mapped)),
      file.path(outdir, paste0(prefix, "_too_few_genes.txt"))
    )
    return(invisible(NULL))
  }

  entrez <- unique(mapped$ENTREZID)
  ego <- enrichGO(
    gene = entrez,
    OrgDb = org.Hs.eg.db,
    keyType = "ENTREZID",
    ont = "ALL",
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    qvalueCutoff = 0.2,
    readable = TRUE
  )
  go_df <- as.data.frame(ego)
  write.csv(go_df, file = file.path(outdir, paste0(prefix, "_GO_enrichment.csv")), row.names = FALSE)

  if (nrow(go_df) > 0) {
    go_dot <- dotplot(ego, showCategory = 15, split = "ONTOLOGY") +
      facet_grid(ONTOLOGY ~ ., scales = "free") +
      ggtitle(paste0(prefix, " GO enrichment"))
    ggsave(file.path(outdir, paste0(prefix, "_GO_dotplot.pdf")), go_dot, width = 10, height = 8)
    ggsave(file.path(outdir, paste0(prefix, "_GO_dotplot.png")), go_dot, width = 10, height = 8, dpi = 300)

    go_bar <- barplot(ego, showCategory = 15, split = "ONTOLOGY") +
      facet_grid(ONTOLOGY ~ ., scales = "free") +
      ggtitle(paste0(prefix, " GO enrichment"))
    ggsave(file.path(outdir, paste0(prefix, "_GO_barplot.pdf")), go_bar, width = 10, height = 8)
    ggsave(file.path(outdir, paste0(prefix, "_GO_barplot.png")), go_bar, width = 10, height = 8, dpi = 300)
  }

  ekegg <- enrichKEGG(
    gene = entrez,
    organism = "hsa",
    pAdjustMethod = "BH",
    pvalueCutoff = kegg_cutoff,
    qvalueCutoff = 1
  )
  kegg_df <- as.data.frame(ekegg)
  if (nrow(kegg_df) > 0) {
    kegg_df$gene_symbol <- vapply(kegg_df$geneID, function(ids) {
      ids <- strsplit(ids, "/")[[1]]
      syms <- mapped$SYMBOL[match(ids, mapped$ENTREZID)]
      paste(na.omit(syms), collapse = "/")
    }, character(1))
  }
  write.csv(kegg_df, file = file.path(outdir, paste0(prefix, "_KEGG_enrichment.csv")), row.names = FALSE)

  if (nrow(kegg_df) > 0) {
    ekegg_readable <- setReadable(ekegg, OrgDb = org.Hs.eg.db, keyType = "ENTREZID")
    kegg_dot <- dotplot(ekegg_readable, showCategory = 15) +
      ggtitle(paste0(prefix, " KEGG enrichment"))
    ggsave(file.path(outdir, paste0(prefix, "_KEGG_dotplot.pdf")), kegg_dot, width = 9, height = 6)
    ggsave(file.path(outdir, paste0(prefix, "_KEGG_dotplot.png")), kegg_dot, width = 9, height = 6, dpi = 300)

    kegg_bar <- barplot(ekegg_readable, showCategory = 15) +
      ggtitle(paste0(prefix, " KEGG enrichment"))
    ggsave(file.path(outdir, paste0(prefix, "_KEGG_barplot.pdf")), kegg_bar, width = 9, height = 6)
    ggsave(file.path(outdir, paste0(prefix, "_KEGG_barplot.png")), kegg_bar, width = 9, height = 6, dpi = 300)
  }

  invisible(list(go = go_df, kegg = kegg_df, mapped = mapped))
}

up_file <- "/Users/a123123/Documents/New project/output/deg_sensitivity/InFC_ProFC_vs_other_OA_chondrocytes_DEG_up.csv"
down_file <- "/Users/a123123/Documents/New project/output/deg_sensitivity/InFC_ProFC_vs_other_OA_chondrocytes_DEG_down.csv"

up_res <- run_enrichment(up_file, "InFC_ProFC_up_DEG", kegg_cutoff = 0.05)
down_res <- run_enrichment(down_file, "InFC_ProFC_down_DEG", kegg_cutoff = 1)

cat("Up DEG mapped genes:", nrow(up_res$mapped), "\n")
cat("Up GO terms:", nrow(up_res$go), "\n")
cat("Up KEGG terms:", nrow(up_res$kegg), "\n")
cat("Down DEG mapped genes:", nrow(down_res$mapped), "\n")
cat("Down GO terms:", nrow(down_res$go), "\n")
cat("Down KEGG terms before strict filtering:", nrow(down_res$kegg), "\n")
