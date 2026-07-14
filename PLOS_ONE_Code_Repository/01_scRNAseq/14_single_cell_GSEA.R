## ===========================
## 0) 环境与依赖
## ===========================
setwd("/Users/a123123/Downloads/singlefinal")
pkgs <- c("tidyverse","data.table","clusterProfiler","msigdbr",
          "enrichplot","ggplot2","openxlsx")
new  <- pkgs[!(pkgs %in% installed.packages()[,"Package"])]
if(length(new)) install.packages(new, repos = "https://cloud.r-project.org")
# Bioc的包（如果 clusterProfiler 没装好再启用下面两行）
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("clusterProfiler","msigdbr","enrichplot"))

suppressPackageStartupMessages({
  library(tidyverse); library(data.table)
  library(clusterProfiler); library(msigdbr); library(enrichplot)
  library(openxlsx)
})

## 输出目录
outdir <- "GSEA_out"
if(!dir.exists(outdir)) dir.create(outdir)

## ===========================
## 1) 读入差异结果（你图里的表）
##    列应包含：p_val, avg_log2FC, p_val_adj, gene
## ===========================
# 👉 把文件名换成你的实际文件名
deg_csv <- "DEGs_oixGeneall.csv"
deg <- fread(deg_csv) |> as.data.frame()

# 基本检查与清洗
stopifnot(all(c("gene","avg_log2FC") %in% colnames(deg)))
deg <- deg |>
  dplyr::filter(!is.na(gene), !is.na(avg_log2FC), gene!="") |>
  dplyr::mutate(gene = toupper(gene)) |>
  dplyr::group_by(gene) |>
  # 若同一基因多行，取 |logFC| 最大的那一行
  dplyr::slice_max(order_by = abs(avg_log2FC), n = 1, with_ties = FALSE) |>
  dplyr::ungroup()

# 保存清洗后的表（可选）
write.xlsx(deg, file.path(outdir, "DEGs_cleaned.xlsx"), overwrite = TRUE)

## ===========================
## 2) 构建 GSEA 的排序向量（ranked list）
##    常用 metric：avg_log2FC
##    也可选 signed -log10(p) * sign(FC)（见下方可选代码）
## ===========================
geneList <- deg$avg_log2FC
names(geneList) <- deg$gene
geneList <- sort(geneList, decreasing = TRUE)

# 可选：用有符号p值替代（如更重视显著性）
#if(all(c("p_val_adj") %in% colnames(deg))){
 #metric <- -log10(pmax(deg$p_val_adj, 1e-300)) * sign(deg$avg_log2FC)
 #names(metric) <- deg$gene
 #geneList <- sort(metric, decreasing = TRUE)
 }

## ===========================
## 3) 获取基因集（MSigDB via msigdbr）
##    可选集合：H（Hallmark），C2:CP:KEGG，C2:CP:REACTOME 等
## ===========================
species <- "Homo sapiens"        # 若大鼠改为 "Rattus norvegicus"

# Hallmark
msig_h <- msigdbr(species = species, category = "H") |>
  dplyr::select(gs_name, gene_symbol)

# KEGG（MSigDB 的 CP:KEGG）
msig_kegg <- msigdbr(species = species, category = "C2", subcategory = "CP:KEGG") |>
  dplyr::select(gs_name, gene_symbol)

# Reactome（可选）
msig_react <- msigdbr(species = species, category = "C2", subcategory = "CP:REACTOME") |>
  dplyr::select(gs_name, gene_symbol)

## ===========================
## 4) 运行 GSEA
## ===========================
set.seed(123)

gsea_H <- GSEA(geneList = geneList,
               TERM2GENE = msig_h,
               pvalueCutoff = 0.05,
               verbose = FALSE)

gsea_KEGG <- GSEA(geneList = geneList,
                  TERM2GENE = msig_kegg,
                  pvalueCutoff = 0.05,
                  verbose = FALSE)

# （可选）Reactome
# gsea_REACT <- GSEA(geneList = geneList,
#                    TERM2GENE = msig_react,
#                    pvalueCutoff = 0.05,
#                    verbose = FALSE)

## ===========================
## 5) 导出结果表
## ===========================
writexl <- function(obj, path){
  if(is.null(obj) || nrow(as.data.frame(obj))==0){
    write.xlsx(data.frame(), path, overwrite = TRUE)
  } else {
    write.xlsx(as.data.frame(obj), path, overwrite = TRUE)
  }
}
writexl(gsea_H,    file.path(outdir, "GSEA_Hallmark.xlsx"))
writexl(gsea_KEGG, file.path(outdir, "GSEA_KEGG.xlsx"))
# writexl(gsea_REACT, file.path(outdir, "GSEA_Reactome.xlsx"))

## ===========================
## 6) 可视化并保存
## ===========================
# Top 通路选择函数
top_terms <- function(gsea_obj, n = 20){
  if(is.null(gsea_obj) || nrow(as.data.frame(gsea_obj))==0) return(character(0))
  head(gsea_obj@result |>
         arrange(p.adjust, desc(NES)) |>
         pull(ID), n)
}

## 6.1 Dotplot（气泡图）
p1 <- tryCatch(dotplot(gsea_H, showCategory = 20) + ggtitle("Hallmark GSEA"), error = function(e) NULL)
p2 <- tryCatch(dotplot(gsea_KEGG, showCategory = 20) + ggtitle("KEGG GSEA"), error = function(e) NULL)
# p3 <- tryCatch(dotplot(gsea_REACT, showCategory = 20) + ggtitle("Reactome GSEA"), error = function(e) NULL)

if(!is.null(p1)) ggsave(file.path(outdir, "GSEA_Hallmark_dotplot.pdf"), p1, width=8, height=6)
if(!is.null(p2)) ggsave(file.path(outdir, "GSEA_KEGG_dotplot.pdf"), p2, width=8, height=6)
# if(!is.null(p3)) ggsave(file.path(outdir, "GSEA_Reactome_dotplot.pdf"), p3, width=8, height=6)

## 6.2 Ridgeplot（山脊图）
rp1 <- tryCatch(ridgeplot(gsea_H, showCategory = 20), error=function(e) NULL)
rp2 <- tryCatch(ridgeplot(gsea_KEGG, showCategory = 20), error=function(e) NULL)
if(!is.null(rp1)) ggsave(file.path(outdir, "GSEA_Hallmark_ridgeplot.pdf"), rp1, width=8, height=6)
if(!is.null(rp2)) ggsave(file.path(outdir, "GSEA_KEGG_ridgeplot.pdf"), rp2, width=8, height=6)

## 6.3 gseaplot2（单条通路曲线）
plot_one_pathway <- function(gsea_obj, term, fname){
  if(is.null(gsea_obj) || length(term)==0) return(invisible(NULL))
  gp <- tryCatch(gseaplot2(gsea_obj, geneSetID = term, pvalue_table = TRUE),
                 error=function(e) NULL)
  if(!is.null(gp)) ggsave(file.path(outdir, fname), gp, width=7.5, height=5.5)
}

# 取各集合前 3 个显著通路做曲线图
for(term in head(top_terms(gsea_H, 3))){
  plot_one_pathway(gsea_H, term, paste0("GSEA_Hallmark_", term, ".pdf"))
}
for(term in head(top_terms(gsea_KEGG, 3))){
  plot_one_pathway(gsea_KEGG, term, paste0("GSEA_KEGG_", term, ".pdf"))
}

## ===========================
## 7) 记录 session 信息（复现用）
## ===========================
sink(file.path(outdir, "sessionInfo.txt"))
print(sessionInfo())
sink()

message("✅ GSEA 完成！结果已输出到: ", normalizePath(outdir))