# 加载绘图包
library(ggplot2)

# 构造数据框（来自你截图）
drug_df <- data.frame(
  Drug = c("LY-2874455 ", "Tazobactam ", "Sparfloxacin ", 
           "Topiroxostat ", "Chlorpropamide ", "Calcifediol ", 
           "Olomoucine ", "Fmk ", "SB-657510 ", "SA-1457810 "),
  Pvalue = c(0.0001375, 0.0001422, 0.0001422, 0.0001434, 0.0001434,
             0.0001434, 0.0001446, 0.0001446, 0.0001446, 0.0001446),
  CombinedScore = c(351502.98, 350094.90, 350094.90, 349746.47, 349746.47,
                    349746.47, 349399.45, 349399.45, 349399.45, 349399.45)
)

# 添加 logP 值
drug_df$logP <- -log10(drug_df$Pvalue)
library(scales)  # 添加此包以支持 comma 格式
ggplot(drug_df, aes(x = CombinedScore,
                    y = reorder(Drug, CombinedScore),
                    fill = logP)) +
  geom_col() +
  scale_fill_gradient(low = "orange", high = "blue") +
  scale_x_continuous(labels = comma) +  # 👈 关键代码：改为普通数字
  labs(
    title = "Drug Enrichment (DSigDB)",
    x = "Combined Score",
    y = NULL,
    fill = expression(-log[10](P))
  ) +
  theme_minimal(base_size = 14)

geom_text(aes(label = scales::comma(CombinedScore)),
          hjust = -0.1, size = 4, color = "black")
ggplot(drug_df, aes(x = CombinedScore,
                    y = reorder(Drug, CombinedScore),
                    
 
                    
                    library(ggplot2)
                    library(scales)
                    
                    ggplot(drug_df, aes(x = logP,
                                        y = reorder(Drug, logP),
                                        fill = logP)) +
                      geom_col(width = 0.6) +
                      geom_text(aes(label = round(logP, 2)), hjust = -0.1, size = 4, color = "black") +
                      scale_fill_gradient(low = "orange", high = "blue") +
                      expand_limits(x = max(drug_df$logP) * 1.1) +
                      labs(
                        title = "Drug Enrichment by Significance (-log10 P)",
                        x = expression(-log[10](P)),
                        y = NULL,
                        fill = expression(-log[10](P))
                      ) +
                      theme_minimal(base_size = 14) +
                      theme(plot.title = element_text(hjust = 0.5))
                    
                    drug_df$score_scaled <- (drug_df$CombinedScore - min(drug_df$CombinedScore)) /
                      (max(drug_df$CombinedScore) - min(drug_df$CombinedScore))
                    aes(x = score_scaled, y = reorder(Drug, score_scaled))
                    
                    ggplot(drug_df, aes(x = score_scaled,
                                        y = reorder(Drug, score_scaled),
                                        fill = logP)) +
                      geom_col(width = 0.6) +
                      geom_text(aes(label = round(score_scaled, 2)), 
                                hjust = -0.1, size = 4, color = "black") +
                      scale_fill_gradient(low = "orange", high = "blue") +
                      expand_limits(x = 1.1) +
                      labs(
                        title = "Drug Enrichment (Normalized Combined Score)",
                        x = "Scaled Combined Score (0–1)",
                        y = NULL,
                        fill = expression(-log[10](P))
                      ) +
                      theme_minimal(base_size = 14) +
                      theme(plot.title = element_text(hjust = 0.5))
                    
                    # 只保留 score_scaled > 0 的药物
                    plot_df <- subset(drug_df, score_scaled > 0)
                    ggplot(plot_df, aes(x = score_scaled,
                                        y = reorder(Drug, score_scaled),
                                        fill = logP)) +
                      geom_col(width = 0.6) +
                      # geom_text(...) 已移除 —— 不再显示条尾数值
                      scale_fill_gradient(low = "orange", high = "blue") +
                      expand_limits(x = 1.1) +
                      labs(
                        title = "Drug Enrichment",
                        x = "Scaled Combined Score (0–1)",
                        y = NULL,
                        fill = expression(-log[10](P))
                      ) +
                      theme_minimal(base_size = 14) +
                      theme(plot.title = element_text(hjust = 0.5))
                    
                    
                    
                    
                    
                    
                    drug_df$score_scaled[drug_df$score_scaled == 0] <- 0.01
                    
                    
                    ggplot(drug_df, aes(x = score_scaled,
                                        y = reorder(Drug, score_scaled),
                                        fill = logP)) +
                      geom_col(width = 0.6) +
                      geom_text(aes(label = round(score_scaled, 2)), 
                                hjust = -0.1, size = 4, color = "black") +
                      scale_fill_gradient(low = "orange", high = "blue") +
                      expand_limits(x = 1.1) +
                      labs(
                        title = "Drug Enrichment (Normalized Combined Score)",
                        x = "Scaled Combined Score (0–1)",
                        y = NULL,
                        fill = expression(-log[10](P))
                      ) +
                      theme_minimal(base_size = 14) +
                      theme(plot.title = element_text(hjust = 0.5))
                    
                    min_nonzero <- min(drug_df$score_scaled[drug_df$score_scaled > 0])
                    drug_df$score_scaled[drug_df$score_scaled == 0] <- min_nonzero * 0.5
                    
                    
                    ggplot(drug_df, aes(x = score_scaled,
                                        y = reorder(Drug, score_scaled),
                                        fill = logP)) +
                      geom_col(width = 0.6) +
                      geom_text(aes(label = round(score_scaled, 2)), 
                                hjust = -0.1, size = 4, color = "black") +
                      scale_fill_gradient(low = "orange", high = "blue") +
                      expand_limits(x = 1.1) +
                      labs(
                        title = "Drug Enrichment (Adjusted Normalized Combined Score)",
                        x = "Scaled Combined Score (0–1)",
                        y = NULL,
                        fill = expression(-log[10](P))
                      ) +
                      theme_minimal(base_size = 14) +
                      theme(plot.title = element_text(hjust = 0.5))
                    
                    
                    
                    # 药物向核心基因（TF / CYBA）连接
edges <- data.frame(from = rep(c("LY-2874455", "Tazobactam", "Sparfloxacin", 
                                   "Topiroxostat", "Chlorpropamide", "Calcifediol"), each = 2), to = rep(c("TF", "CYBA","SERPINE1"), times = 6)
                  
                    
                    
library(igraph)
                    
g <- graph_from_data_frame(edges, directed = TRUE)
                    
                    
library(ggraph)
library(ggplot2)
                    
ggraph(g, layout = "fr") +  # fruchterman-reingold 布局
                      geom_edge_link()  +
                      geom_node_point(aes(color = name %in% c("TF", "CYBA")), size = 6) +
                      geom_node_text(aes(label = name), repel = TRUE, size = 5) +
                      scale_color_manual(values = c("TRUE" = "red", "FALSE" = "skyblue")) +
                      theme_void() +
                      labs(title = "Drug → Target Regulatory Network (TF & CYBA)")
                    
                    
                    
                    
                    
                    
                    
                    
                    
                    
                    
                    
                    
                    
                    
                    
                    
                                       
                   