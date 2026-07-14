## 1) 通路级别通信概率（生成 cellchat@netP）
cellchat <- computeCommunProbPathway(cellchat)

## 2) 汇总网络 + 计算中心性（用于角色/模式分析）
cellchat <- aggregateNet(cellchat) 
cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")

## 3) 选择聚类数 K（用于“outgoing pattern”聚类）
selectK(cellchat, pattern = "outgoing")  # 会弹出图，按肘部/轮廓系数选 K

## 4) 识别“外泌/发出端”信号模式并作图
# 举例：如果上一步你决定 K = 8（请替换为你选择的 K）
#cellchat <- identifyCommunicationPatterns(cellchat, pattern = "outgoing", k = 8)
# 在 selectK 之前切回单线程，并确保加载 NMF
future::plan("sequential")
library(NMF)

#（确保之前已做过通路级计算）
# cellchat <- computeCommunProb(cellchat, raw.use = TRUE)
# cellchat <- computeCommunProbPathway(cellchat)
# cellchat <- aggregateNet(cellchat)
# cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")

set.seed(123)
selectK(cellchat, pattern = "outgoing")   # 现在应能正常弹出 rank 评估图
cellchat <- identifyCommunicationPatterns(cellchat, pattern = "outgoing", k = 3)
# 全部通路：生成和你截图样式一致的“Outgoing signaling patterns”热图
pdf("Outgoing_signaling_patterns.pdf", width = 8, height = 6)
netAnalysis_signalingRole_heatmap(cellchat, pattern = "outgoing",
                                  title = "Outgoing signaling patterns")
dev.off()

## 0) 为避免并行包加载问题：单线程 + 显式加载 NMF
future::plan("sequential")
library(NMF)

## 1) 选择 incoming 的聚类数 K（会弹出评估图）
selectK(cellchat, pattern = "incoming")      # 看 Cophenetic / Silhouette 选 K

## 2) 识别“入向模式”并绘制全量热图
# 例如你决定 k = 3（请替换为你自己的 K）
cellchat <- identifyCommunicationPatterns(cellchat, pattern = "incoming", k = 2)

pdf("Incoming_signaling_patterns_all2.pdf", width = 8, height = 6)
netAnalysis_signalingRole_heatmap(cellchat, pattern = "incoming",
                                  title = "Incoming signaling patterns")
dev.off()
# 已完成：computeCommunProbPathway -> aggregateNet -> netAnalysis_computeCentrality
# 若还没做，先补：
# cellchat <- computeCommunProb(cellchat, raw.use = TRUE)
# cellchat <- computeCommunProbPathway(cellchat)
# cellchat <- aggregateNet(cellchat)
# cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")

library(ggplot2)

# 1) 生成散点图（默认：x=Outgoing interaction strength，y=Incoming interaction strength，
#    点大小=Number of interactions，自动加上细胞类型标签）
p <- netAnalysis_signalingRole_scatter(cellchat,
                                       title = " ",
                                       font.size = 4)   # 标签字号可调

# 2) 可选：让“Count”作为气泡大小图例名，并把背景/坐标轴调得更像论文图
p <- p +
  guides(size = guide_legend(title = "Count")) +
  labs(x = "Outgoing interaction strength",
       y = "Incoming interaction strength") +
  theme_bw(base_size = 12) +
  theme(panel.grid = element_blank())

# 3) 保存
ggsave("SignalingRole_scatter.pdf", p, width = 6.5, height = 5.0)
ggsave("SignalingRole_scatter.png", p, width = 6.5, height = 5.0, dpi = 300)
