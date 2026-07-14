# ====== 依赖 ======
library(ggplot2)
library(ggExtra)
library(dplyr)

# ====== 输入对象说明 ======
# expr_t: 行=样本, 列=基因 的表达矩阵
# rt    : 行=样本, 列=免疫细胞比例 的 CIBERSORT 结果矩阵

# 若样本名可能带空格/点号，先清理一下
rownames(expr_t) <- trimws(rownames(expr_t))
rt <- im_cibersort %>% as.data.frame()
rownames(rt)     <- trimws(rownames(rt))

# 对齐样本
rownames(rt) <- rt[,1]
rt <- rt[, -1]
common <- intersect(rownames(expr_t), rownames(rt))
expr_t <- expr_t[common, , drop = FALSE]
rt     <- rt[common, , drop = FALSE]

# ====== 画图函数 ======
plot_gene_vs_cell <- function(gene, cell_col,
                              x_fill = "#FFA200",    # 顶部密度（橙）
                              y_fill = "#0048FF") {  # 右侧密度（蓝）
  stopifnot(gene %in% colnames(expr_t))
  stopifnot(cell_col %in% colnames(rt))
  
  df <- data.frame(
    gene_expr = as.numeric(expr_t[, "SPP1"]),
    cell_frac = as.numeric(rt[, cell_col])
  ) %>% na.omit()
  
  # 皮尔逊相关
  ct <- cor.test(df$gene_expr, df$cell_frac, method = "pearson")
  r  <- unname(ct$estimate)
  p  <- ct$p.value
 
  # 主图
  p_main <- ggplot(df, aes(x = gene_expr, y = cell_frac)) +
    geom_point(size = 2, color = "black") +
    geom_smooth(method = "lm", se = TRUE,
                color = "#2E6BE6", fill = "grey80", size = 1) +
    labs(x = paste(gene, "expression"),
         y = gsub("_", " ", sub("_CIBERSORT$", "", cell_col))) +
    theme_bw(base_size = 14) +
    theme(panel.grid = element_line(color = "grey90"),
          panel.border = element_rect(color = "grey50", size = 0.8),
          plot.title = element_text(hjust = 0.5)) +
    annotate("text",
             x = min(df$gene_expr) + 0.05*diff(range(df$gene_expr)),
             y = max(df$cell_frac) - 0.05*diff(range(df$cell_frac)),
             label = sprintf("italic(R) == %.2f ~ \",\" ~ italic(p) == %.3f", r, p),
             parse = TRUE, hjust = 0, vjust = 1, size = 5)
  
  # 添加上/右边缘密度
  ggMarginal(p_main, type = "density", margins = "both",
             xparams = list(fill = x_fill, color = NA),
             yparams = list(fill = y_fill, color = NA))
}
p
# ====== 作图：以 Macrophages_M2_CIBERSORT 为例 ======
cell_col <- "NK_cells_activated_CIBERSORT"

p_cyba <- plot_gene_vs_cell("CYBA", cell_col)
p_spp1 <- plot_gene_vs_cell("SPP1", cell_col)

# 保存
ggplot2::ggsave("CYBA_Plasma_cells_CIBERSORT.pdf", p_cyba, width = 5.5, height = 4.8)
ggplot2::ggsave("SPP1_NK_cells_activated.pdf", p_spp1, width = 5.5, height = 4.8)
