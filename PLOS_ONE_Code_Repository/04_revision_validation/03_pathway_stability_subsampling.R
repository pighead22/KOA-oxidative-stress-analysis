suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
})

set.seed(20260711)

n_iter <- 100
sample_fraction <- 0.80
min_pct <- 0.10
logfc_cutoff <- 1
stability_padj_cutoff <- 0.05
min_overlap <- 2

outdir <- "/Users/a123123/Documents/New project/output/deg_sensitivity/subsampling_stability"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

obj_path <- "/Users/a123123/Downloads/singlefinal/7pbmc_celltype.rds"
deg_full_file <- "/Users/a123123/Documents/New project/output/deg_sensitivity/InFC_ProFC_vs_other_OA_chondrocytes_DEG_full_minpct0.10_logfc0.25.csv"
go_file <- "/Users/a123123/Documents/New project/output/deg_sensitivity/enrichment/InFC_ProFC_up_DEG_GO_enrichment.csv"
kegg_file <- "/Users/a123123/Documents/New project/output/deg_sensitivity/enrichment/InFC_ProFC_up_DEG_KEGG_enrichment.csv"

obj <- readRDS(obj_path)
DefaultAssay(obj) <- "RNA"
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

rare_cells <- colnames(oa)[oa$rare_status == "InFC_ProFC"]
other_cells <- colnames(oa)[oa$rare_status == "Other_OA_chondrocytes"]
subsample_n <- floor(length(rare_cells) * sample_fraction)

deg_full <- read.csv(deg_full_file, check.names = FALSE)
tested_genes <- intersect(deg_full$gene, rownames(oa))

mat <- GetAssayData(oa, assay = "RNA", slot = "data")[tested_genes, , drop = FALSE]
mat_linear <- mat
mat_linear@x <- expm1(mat_linear@x)
other_mat <- mat[, other_cells, drop = FALSE]
other_linear <- mat_linear[, other_cells, drop = FALSE]
other_mean_linear <- Matrix::rowMeans(other_linear)
other_pct <- Matrix::rowMeans(other_mat > 0)

parse_gene_set <- function(x) {
  unique(trimws(unlist(strsplit(as.character(x), "/"))))
}

make_go_sets <- function(go_df, n_per_ontology = 10) {
  go_df %>%
    filter(!is.na(p.adjust), p.adjust < 0.05, ONTOLOGY %in% c("BP", "CC", "MF")) %>%
    group_by(ONTOLOGY) %>%
    arrange(p.adjust, .by_group = TRUE) %>%
    slice_head(n = n_per_ontology) %>%
    ungroup() %>%
    transmute(
      source = "GO",
      category = ONTOLOGY,
      pathway_id = ID,
      pathway = Description,
      original_p_adjust = p.adjust,
      genes = geneID
    )
}

make_kegg_sets <- function(kegg_df, n = 20) {
  gene_col <- if ("gene_symbol" %in% colnames(kegg_df)) "gene_symbol" else "geneID"
  kegg_df %>%
    filter(!is.na(p.adjust), p.adjust < 0.05) %>%
    arrange(p.adjust) %>%
    slice_head(n = n) %>%
    transmute(
      source = "KEGG",
      category = "KEGG",
      pathway_id = ID,
      pathway = Description,
      original_p_adjust = p.adjust,
      genes = .data[[gene_col]]
    )
}

go_sets <- make_go_sets(read.csv(go_file, check.names = FALSE), n_per_ontology = 10)
kegg_sets <- make_kegg_sets(read.csv(kegg_file, check.names = FALSE), n = 20)
pathway_sets <- bind_rows(go_sets, kegg_sets) %>%
  mutate(
    set_genes = lapply(genes, function(x) intersect(parse_gene_set(x), tested_genes)),
    set_size = vapply(set_genes, length, integer(1))
  ) %>%
  filter(set_size >= min_overlap)

universe <- tested_genes
universe_n <- length(universe)

test_pathways <- function(up_genes, iteration) {
  n_up <- length(up_genes)
  if (n_up == 0) {
    return(pathway_sets %>%
      transmute(
        iteration = iteration,
        source, category, pathway_id, pathway, original_p_adjust, set_size,
        up_gene_count = n_up,
        overlap_count = 0L,
        overlap_genes = "",
        p_value = 1,
        p_adjust = 1,
        stable = FALSE
      ))
  }

  res <- pathway_sets %>%
    rowwise() %>%
    mutate(
      overlap_genes_list = list(intersect(set_genes, up_genes)),
      overlap_count = length(overlap_genes_list),
      overlap_genes = paste(overlap_genes_list, collapse = "/"),
      p_value = phyper(
        q = overlap_count - 1,
        m = set_size,
        n = universe_n - set_size,
        k = n_up,
        lower.tail = FALSE
      )
    ) %>%
    ungroup() %>%
    group_by(source) %>%
    mutate(p_adjust = p.adjust(p_value, method = "BH")) %>%
    ungroup() %>%
    mutate(
      iteration = iteration,
      up_gene_count = n_up,
      stable = p_adjust < stability_padj_cutoff & overlap_count >= min_overlap
    ) %>%
    select(
      iteration, source, category, pathway_id, pathway, original_p_adjust, set_size,
      up_gene_count, overlap_count, overlap_genes, p_value, p_adjust, stable
    )
  res
}

all_results <- vector("list", n_iter)
up_gene_counts <- integer(n_iter)

for (i in seq_len(n_iter)) {
  sampled_rare <- sample(rare_cells, size = subsample_n, replace = FALSE)
  rare_mat <- mat[, sampled_rare, drop = FALSE]
  rare_linear <- mat_linear[, sampled_rare, drop = FALSE]
  rare_mean_linear <- Matrix::rowMeans(rare_linear)
  rare_pct <- Matrix::rowMeans(rare_mat > 0)

  # Approximate Seurat avg_log2FC from log-normalized data by reversing log1p
  # before calculating fold change. This keeps 100 subsampling iterations fast.
  avg_log2fc <- log2((rare_mean_linear + 1e-9) / (other_mean_linear + 1e-9))
  keep <- (rare_pct >= min_pct | other_pct >= min_pct) & avg_log2fc > logfc_cutoff
  up_genes <- names(avg_log2fc)[keep]
  up_gene_counts[i] <- length(up_genes)
  all_results[[i]] <- test_pathways(up_genes, i)
}

long_df <- bind_rows(all_results)
summary_df <- long_df %>%
  group_by(source, category, pathway_id, pathway, original_p_adjust, set_size) %>%
  summarise(
    n_iterations = n_iter,
    stable_n = sum(stable),
    stability_frequency = stable_n / n_iterations,
    median_overlap_count = median(overlap_count),
    min_overlap_count = min(overlap_count),
    max_overlap_count = max(overlap_count),
    median_p_adjust = median(p_adjust),
    median_up_gene_count = median(up_gene_count),
    .groups = "drop"
  ) %>%
  arrange(source, desc(stability_frequency), original_p_adjust)

run_info <- data.frame(
  n_iter = n_iter,
  sample_fraction = sample_fraction,
  rare_cells_total = length(rare_cells),
  rare_cells_per_iteration = subsample_n,
  other_oa_cells = length(other_cells),
  universe_genes = universe_n,
  min_pct = min_pct,
  logfc_cutoff = logfc_cutoff,
  stability_padj_cutoff = stability_padj_cutoff,
  min_overlap = min_overlap,
  median_up_gene_count = median(up_gene_counts),
  min_up_gene_count = min(up_gene_counts),
  max_up_gene_count = max(up_gene_counts)
)

write.csv(run_info, file.path(outdir, "InFC_ProFC_subsampling_run_info.csv"), row.names = FALSE)
write.csv(long_df, file.path(outdir, "InFC_ProFC_pathway_stability_long.csv"), row.names = FALSE)
write.csv(summary_df, file.path(outdir, "InFC_ProFC_pathway_stability_summary.csv"), row.names = FALSE)

cat("Run info:\n")
print(run_info)
cat("\nTop stable pathways:\n")
print(head(summary_df, 30))
