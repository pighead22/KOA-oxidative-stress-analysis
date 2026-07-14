library(GGally)
library(ggplot2)

# 假设你已有 expr_t （样本 × 基因 + group）
# 选取感兴趣的核心基因（你可替换为你实际的候选基因）
core_genes <- c("WDR74", "MGLL", "SLC4A7", "GLIPR1", "ABCE1", 
                "CCT2", "DCAF13", "TNFRSF12A", "EEF1E1", "TMEM38B")

# 从 expr_t 中提取核心基因表达数据
expr_core <- expr_t[, gene_list]


# 使用 GGally::ggpairs 绘制相关性矩阵
p <- ggpairs(
  expr_core,
  lower = list(continuous = wrap("smooth", alpha = 0.3, color = "deeppink")),  # 散点图+拟合线
  diag = list(continuous = wrap("densityDiag", fill = "#c69")),                # 对角线密度图
  upper = list(continuous = wrap("cor", size = 4))                             # 皮尔森r值
)

print(p)
library(GGally)

ggpairs(
  expr_core,  # 表达矩阵：样本 × 基因
  lower = list(
    continuous = wrap("smooth", color = "deeppink", alpha = 0.3, size = 0.5)
  ),
  diag = list(
    continuous = wrap("densityDiag", fill = "#c69")
  ),
  upper = list(
    continuous = wrap( size = 6, digits = 0, display.grid = FALSE, use = "pairwise")
  )
) +
  theme(
    axis.text = element_text(size = 14),       # 基因标签放大
    strip.text = element_text(size = 14)       # 对角线上的基因名字体放大
  )
print(p)
