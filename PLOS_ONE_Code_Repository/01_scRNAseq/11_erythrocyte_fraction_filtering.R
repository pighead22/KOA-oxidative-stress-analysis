# 每个样本的总细胞数
total_cells <- table(Bra_rna$orig.ident)

# 每个样本中 percent.HB > 1 的细胞数
high_hb_cells <- table(pbmc$orig.ident[pbmc$percent.HB > 1])

# 合并为数据框查看占比
hb_summary <- data.frame(
  Sample = names(total_cells),
  Total_Cells = as.vector(total_cells),
  High_HB_Cells = as.vector(high_hb_cells[names(total_cells)]),
  stringsAsFactors = FALSE
)

# 将 NA（表示该组无高HB）替换为 0
hb_summary$High_HB_Cells[is.na(hb_summary$High_HB_Cells)] <- 0

# 添加百分比列
hb_summary$High_HB_Percent <- round(100 * hb_summary$High_HB_Cells / hb_summary$Total_Cells, 2)

hb_summary
