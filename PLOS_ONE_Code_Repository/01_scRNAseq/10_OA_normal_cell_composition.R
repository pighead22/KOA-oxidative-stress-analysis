pbmc$group <- ifelse(pbmc$orig.ident %in% c("GSM5203389", "GSM5203390", "GSM5203391"),
                     "Normal", "OA")



# 计算细胞组成比例
cell.prop <- as.data.frame(prop.table(table(pbmc$celltype.main, pbmc$group), margin = 2))
colnames(cell.prop) <- c("celltype", "group", "proportion")



library(ggplot2)

p <- ggplot(cell.prop, aes(x = group, y = proportion, fill = celltype)) +
  geom_bar(stat = "identity", position = "fill") +
  theme_bw() +
  labs(x = "Group", y = "Proportion", fill = "Cell Type") +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5),
        axis.ticks.length = unit(0.3, "cm"),
        legend.position = "right")

ggsave("OA_vs_Normal_cell_composition.pdf", p, width = 5, height = 9)
