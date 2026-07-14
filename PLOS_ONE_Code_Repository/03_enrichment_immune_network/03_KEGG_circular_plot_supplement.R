
KEGG$Genes <- sapply(KEGG$geneID, function(x) {
  if (x == "") return("")  # 若为空跳过
  entrez_vec <- unlist(strsplit(x, "/"))
  symbol_vec <- id$ID[match(entrez_vec, as.character(id$entrezID))]  # 使用 ID 列匹配
  paste(symbol_vec, collapse = ", ")
})


library(org.Hs.eg.db)
library(clusterProfiler)

# 提取 KEGG 结果为数据框
KEGG <- as.data.frame(kk)

# 替换 geneID 成基因 Symbol
KEGG$Genes <- sapply(KEGG$geneID, function(x) {
  ids <- unlist(strsplit(x, "/"))
  symbols <- mapIds(org.Hs.eg.db,
                    keys = ids,
                    column = "SYMBOL",
                    keytype = "ENTREZID",
                    multiVals = "first")
  paste(symbols, collapse = ", ")
})

# 构建 KEGG 数据框用于 circle_dat
kegg <- data.frame(
  Category = "ALL",
  ID = KEGG$ID,
  Term = KEGG$Description,
  Genes = KEGG$Genes,
  adj_pval = KEGG$pvalue
)

# 构建基因列表（确保是 SYMBOL 和 logFC）
genelist <- data.frame(ID = id$ID, logFC = id$logFC)
row.names(genelist) <- genelist$ID

# 构建 circle_dat 数据
circ_kegg <- circle_dat(kegg, genelist)













