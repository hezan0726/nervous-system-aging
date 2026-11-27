#打分
EXN <- AddModuleScore(
  object = EXN,
  features =list(geneset$glu) ,
  ctrl = 5,
  name = 'glu'
)
INN <- AddModuleScore(
  object = INN,
  features =list(geneset$GABA) ,
  ctrl = 5,
  name = 'GABA'
)

library(ggridges)
ggplot(EXN@meta.data, aes(x = glu1, y = group, fill = group)) +
  geom_density_ridges(quantile_lines = TRUE,alpha = 0.7) +
  theme_ridges() + #scale_x_continuous(expand = c(0.01, 0))+
  theme(legend.position = "right")
ggpubr::ggviolin(sobj@meta.data, x='group', y='glu1', fill = 'group', width = 0.5)+#facet_wrap(~celltype)+
  geom_boxplot(width=0.3)+
  #  scale_fill_manual(values = rep(c('#d8d3cd','#94d6d4','#68a6b5','#05717c'),2))+
  ggpubr::stat_compare_means(comparisons = list(c("A1", "A2"),c("A3", "A2"),c("A3", "A4-Veh")))
ggplot(sobj@meta.data,aes(group,glu1,fill=group))+
  geom_violin(trim=FALSE,show.legend=FALSE)+
  stat_summary(fun.data="mean_sdl",fun.args=list(mult=1),geom="pointrange",color="black",show.legend=FALSE)+
  scale_fill_brewer(palette="Set2")+
  theme_bw(base_size=15)

#cellchat
################################################################################
# CellChat 差异细胞通讯分析：a4 vs a3
# 参考：生信菜鸟团《CellChat细胞通讯分析（三）多组别比较分析》
# 前提：a3、a4 为两个 Seurat 对象，细胞类型在 meta.data 的 "celltype" 列
# 注意：比较分析要求两组具有相同的细胞类型组成；
#       若两组细胞类型不完全一致，需用 liftCellChat 统一后再比较
################################################################################

library(Seurat)
library(CellChat)
library(patchwork)
library(ComplexHeatmap)
devtools::install_github('immunogenomics/presto')

options(stringsAsFactors = FALSE)
future::plan("multisession", workers = 4)   # 8万细胞量级，建议多线程
options(future.globals.maxSize = 8 * 1024^3)   # 提到 8 GB，按机器内存调整
dir.create("cellchat_compare", showWarnings = FALSE)
setwd("cellchat_compare")
a3=subset(sobj,group=='A3')
a4=subset(sobj,group=='A4-Veh')
################################################################################
# Step 1. 分别为 a3 / a4 构建 CellChat 对象并推断通讯网络（单组标准流程）
################################################################################

run_cellchat <- function(seu, species = c("human", "mouse"),
                         db.search = "Secreted Signaling") {   # ★ 新增参数
  species <- match.arg(species)
  
  data.input <- GetAssayData(seu, assay = "RNA", slot = "data")
  meta <- seu@meta.data
  meta$celltype <- factor(meta$celltype)
  
  cellchat <- createCellChat(object = data.input, meta = meta, group.by = "celltype")
  
  # ★ 在 subsetData 之前设置数据库
  DB <- if (species == "human") CellChatDB.human else CellChatDB.mouse
  cellchat@DB <- if (is.null(db.search)) DB else subsetDB(DB, search = db.search)
  
  cellchat <- subsetData(cellchat)
  cellchat <- identifyOverExpressedGenes(cellchat)
  cellchat <- identifyOverExpressedInteractions(cellchat)
  cellchat <- smoothData(cellchat, adj = PPI.human)
  
  # 非蛋白信号通常较弱，官方建议用 truncatedMean 以提高检出灵敏度 [^18^]
  cellchat <- computeCommunProb(cellchat, raw.use = FALSE, population.size = TRUE,
                                type = "truncatedMean", trim = 0.1)
  cellchat <- filterCommunication(cellchat, min.cells = 10)
  
  cellchat <- computeCommunProbPathway(cellchat)
  cellchat <- aggregateNet(cellchat)
  cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")
  
  return(cellchat)
}



# 只看非蛋白信号（神经递质、代谢物等）
cellchat.a3.np <- run_cellchat(a3, species = "human", db.search = "Non-protein Signaling")
cellchat.a4.np <- run_cellchat(a4, species = "human", db.search = "Non-protein Signaling")
object.list.np <- list(a3 = cellchat.a3.np, a4 = cellchat.a4.np)
cellchat.np <- mergeCellChat(object.list.np, add.names = names(object.list.np))

# 之后差异比较代码和之前完全一样
rankNet(cellchat.np, mode = "comparison", stacked = TRUE, do.stat = TRUE)




################################################################################
# Part I. 宏观比较：互作总数、强度、差异网络
################################################################################

## 1.1 总互作数量 & 总强度比较 ---------------------------------------------
gg1 <- compareInteractions(cellchat.np, show.legend = FALSE, group = c(1, 2))
gg2 <- compareInteractions(cellchat.np, show.legend = FALSE, group = c(1, 2), measure = "weight")
pdf("1.1_total_interactions.pdf", width = 8, height = 4)
print(gg1 + gg2)
dev.off()

## 1.2 差异互作 circle plot（红=在a4中增加，蓝=减少） -----------------------
pdf("1.2_diff_circle.pdf", width = 12, height = 6)
par(mfrow = c(1, 2), xpd = TRUE)
netVisual_diffInteraction(cellchat.np, weight.scale = TRUE, comparison = c(1, 2))
netVisual_diffInteraction(cellchat.np, weight.scale = TRUE, measure = "weight", comparison = c(1, 2))
dev.off()

## 1.2 差异互作热图 ---------------------------------------------------------
gg1 <- netVisual_heatmap(cellchat, comparison = c(1, 2))
gg2 <- netVisual_heatmap(cellchat, measure = "weight", comparison = c(1, 2))
pdf("1.2_diff_heatmap.pdf", width = 12, height = 6)
draw(gg1 + gg2)
dev.off()

## 1.2 各组互作数量总览 circle plot（统一边的粗细便于肉眼比较） -------------
weight.max <- getMaxWeight(object.list, attribute = c("idents", "count"))
pdf("1.2_overview_circle.pdf", width = 12, height = 6)
par(mfrow = c(1, 2), xpd = TRUE)
for (i in 1:length(object.list)) {
  netVisual_circle(object.list[[i]]@net$count,
                   weight.scale = TRUE, label.edge = FALSE,
                   edge.weight.max = weight.max[2], edge.width.max = 12,
                   title.name = paste0("Number of interactions - ", names(object.list)[i]))
}
dev.off()

## 1.3 二维空间比较主要 sources / targets（统一点大小） ---------------------
num.link <- sapply(object.list.np, function(x) {
  rowSums(x@net$count) + colSums(x@net$count) - diag(x@net$count)
})
weight.MinMax <- c(min(num.link), max(num.link))
gg <- list()
for (i in 1:length(object.list.np)) {
  gg[[i]] <- netAnalysis_signalingRole_scatter(object.list.np[[i]],
                                               title = names(object.list.np)[i],
                                               weight.MinMax = weight.MinMax)
}
pdf("1.3_signalingRole_scatter.pdf", width = 12, height = 5)
print(patchwork::wrap_plots(plots = gg))
dev.off()

## 1.3 指定细胞群的信号变化（把 "某细胞类型" 换成你的细胞名，可查 levels(cellchat@idents)）
netAnalysis_signalingChanges_scatter(cellchat.np, idents.use = "Astro", signaling.exclude = "Cholesterol")
# print(gg1)

################################################################################
# Part II. 保守性 vs 条件特异性信号通路
################################################################################

## 2.1 通路信息流比较（a3/a4 中分别富集的通路排名） -------------------------
gg1 <- rankNet(cellchat.np, mode = "comparison", stacked = TRUE,  do.stat = TRUE, comparison = c(1, 2))
gg2 <- rankNet(cellchat.np, mode = "comparison", stacked = FALSE, do.stat = TRUE, comparison = c(1, 2))
pdf("2.1_rankNet_information_flow.pdf", width = 12, height = 7)
print(gg1 + gg2)
dev.off()

## 2.2 outgoing / incoming / overall 信号模式热图（两组并排） ---------------
i <- 1
pathway.union <- union(object.list[[i]]@netP$pathways, object.list[[i+1]]@netP$pathways)

pdf("2.2_signalingRole_heatmap_outgoing.pdf", width = 14, height = 8)
ht1 <- netAnalysis_signalingRole_heatmap(object.list[[i]],   pattern = "outgoing",
                                         signaling = pathway.union, title = names(object.list)[i],
                                         width = 6, height = 10)
ht2 <- netAnalysis_signalingRole_heatmap(object.list[[i+1]], pattern = "outgoing",
                                         signaling = pathway.union, title = names(object.list)[i+1],
                                         width = 6, height = 10)
draw(ht1 + ht2, ht_gap = unit(0.5, "cm"))
dev.off()

pdf("2.2_signalingRole_heatmap_incoming.pdf", width = 14, height = 8)
ht1 <- netAnalysis_signalingRole_heatmap(object.list[[i]],   pattern = "incoming",
                                         signaling = pathway.union, title = names(object.list)[i],
                                         width = 6, height = 10, color.heatmap = "GnBu")
ht2 <- netAnalysis_signalingRole_heatmap(object.list[[i+1]], pattern = "incoming",
                                         signaling = pathway.union, title = names(object.list)[i+1],
                                         width = 6, height = 10, color.heatmap = "GnBu")
draw(ht1 + ht2, ht_gap = unit(0.5, "cm"))
dev.off()

## 2.3（可选）基于功能/结构相似性的通路聚类 & 通路距离排序 ------------------
# cellchat <- computeNetSimilarityPairwise(cellchat, type = "functional", comparison = c(1, 2))
# cellchat <- netEmbedding(cellchat, type = "functional", comparison = c(1, 2))
# cellchat <- netClustering(cellchat, type = "functional", comparison = c(1, 2))
# netVisual_embeddingPairwise(cellchat, type = "functional", label.size = 3.5, comparison = c(1, 2))
# rankSimilarity(cellchat, type = "functional", comparison1 = c(1, 2), comparison2 = c(1, 2))

################################################################################
# Part III. 上调 / 下调的配体-受体对
################################################################################

## 3.1 全部细胞群的差异通讯气泡图（去掉 sources.use/targets.use 即为全细胞群比较）
gg1 <- netVisual_bubble(cellchat.np, comparison = c(1, 2), angle.x = 45)
pdf("3.1_bubble_all.pdf", width = 16, height = 10)
print(gg1)
dev.off()

## 3.1 a4 中上调 / 下调的信号（max.dataset=2 表示在a4中更强，=1 表示在a3中更强）
gg1 <- netVisual_bubble(cellchat, comparison = c(1, 2), max.dataset = 2,
                        title.name = "Increased signaling in a4",
                        angle.x = 45, remove.isolate = TRUE)
gg2 <- netVisual_bubble(cellchat, comparison = c(1, 2), max.dataset = 1,
                        title.name = "Decreased signaling in a4 (increased in a3)",
                        angle.x = 45, remove.isolate = TRUE)
pdf("3.1_bubble_up_down.pdf", width = 16, height = 8)
print(gg1 + gg2)
dev.off()

# 只想看某类细胞发出的信号时加 sources.use / targets.use，如：
netVisual_bubble(cellchat.np, sources.use = c("Astro",'InN'), targets.use = c("Astro",'InN'),
                 comparison = c(1,2), max.dataset = 2, angle.x = 45, remove.isolate = TRUE)

## 3.2 基于差异表达（DEG）识别失调信号 --------------------------------------
pos.dataset  <- "a4"          # 定义正数据集（a4 相对 a3 的 fold change 为正）
features.name <- pos.dataset

cellchat.np <- identifyOverExpressedGenes(cellchat.np,
                                          group.dataset  = "datasets",
                                          pos.dataset    = pos.dataset,
                                          features.name  = features.name,
                                          only.pos       = FALSE,
                                          thresh.pc      = 0.1,
                                          thresh.fc      = 0.1,
                                          thresh.p       = 1)

net <- netMappingDEG(cellchat.np, features.name = features.name)

# a4 中上调（配体在a4中上调）的 L-R 对
net.up <- subsetCommunication(cellchat, net = net, datasets = "a4",
                              ligand.logFC = 0.2, receptor.logFC = NULL)
# a4 中下调（即 a3 中上调）的 L-R 对
net.down <- subsetCommunication(cellchat, net = net, datasets = "a3",
                                ligand.logFC = -0.1, receptor.logFC = -0.1)

gene.up   <- extractGeneSubsetFromPair(net.up, cellchat)
gene.down <- extractGeneSubsetFromPair(net.down, cellchat)

write.csv(net.up,   "3.2_LR_up_in_a4.csv",   row.names = FALSE)
write.csv(net.down, "3.2_LR_down_in_a4.csv", row.names = FALSE)

pairLR.use.up   <- net.up[,   "interaction_name", drop = FALSE]
pairLR.use.down <- net.down[, "interaction_name", drop = FALSE]

gg1 <- netVisual_bubble(cellchat, pairLR.use = pairLR.use.up,
                        comparison = c(1, 2), angle.x = 90, remove.isolate = TRUE,
                        title.name = "Up-regulated signaling in a4")
gg2 <- netVisual_bubble(cellchat, pairLR.use = pairLR.use.down,
                        comparison = c(1, 2), angle.x = 90, remove.isolate = TRUE,
                        title.name = "Down-regulated signaling in a4")
pdf("3.2_DEG_based_bubble.pdf", width = 16, height = 8)
print(gg1 + gg2)
dev.off()

saveRDS(cellchat, "cellchat_merged_a3_a4.rds")

pathways.show <- c("Cholesterol") 
par(mfrow = c(1,2), xpd=TRUE)
for (i in 1:length(object.list.np)) {
  netVisual_aggregate(object.list.np[[i]], signaling = pathways.show, layout = "chord",
                      signaling.name = paste(pathways.show, names(object.list.np)[i]))
}





count.a3 <- object.list.np$a3@net$count
count.a4 <- object.list.np$a4@net$count

count.diff <- count.a4 - count.a3      # >0 即在a4中新增/增多
round(count.diff)

# 整理成长表，只看增加的
library(dplyr); library(tidyr)
df.count.diff <- as.data.frame(count.diff) %>%
  tibble::rownames_to_column("source") %>%
  pivot_longer(-source, names_to = "target", values_to = "diff.count") %>%
  mutate(count.a3 = as.vector(count.a3),
         count.a4 = as.vector(count.a4)) %>%
  filter(diff.count > 0) %>%
  arrange(desc(diff.count))
# max.dataset = 2 → 只显示在 a4 中更强/特有的 L-R 对
gg <- netVisual_bubble(cellchat.np, comparison = c(1, 2), max.dataset = 2,
                       remove.isolate = TRUE, angle.x = 45,
                       title.name = "Increased signaling in a4")
print(gg)

# 气泡图背后的数据也可以直接拿出来
df.up <- gg$data
eps <- 1e-5
df.plot <- df.up %>%
  mutate(
    pair   = paste(source, target, sep = " -> "),          # 细胞互作对
    x.lab  = paste0(pair, " (", dataset, ")"),             # x轴：互作对+分组
    logp   = -log10(pval + eps),                           # p=0 时避免 Inf
    prob.plot = ifelse(prob == 0, NA, prob)                # prob=0 的点不画（可选）
  )
ord <- df.plot %>%
  group_by(interaction_name_2) %>%
  summarise(m = mean(prob, na.rm = TRUE),
            pw = dplyr::first(pathway_name)) %>%
  arrange(pw, desc(m))
df.plot$interaction_name_2 <- factor(df.plot$interaction_name_2,
                                     levels = rev(ord$interaction_name_2))

# ---- 画图 ----
ggplot(df.plot, aes(x = pair, y = interaction_name_2)) +
  geom_point(aes(size = 15, color = prob)) +
  scale_color_gradientn(colors = c( "#def2da", "#0f6ead"),
                        na.value = "grey90",
                        name = "Commun.\nProb.") +
  
  scale_x_discrete(guide = guide_axis(angle = 90)) +
  labs(x = NULL, y = NULL,
       title = "Increased signaling in a4 (vs a3)") +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.major = element_line(color = "grey90", linewidth = 0.3),
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    plot.title = element_text(hjust = 0.5, face = "bold")
  )

print(p)
# 只看 MG 发出的、在 a4 中增加的互作
netVisual_bubble(cellchat, sources.use = "MG",
                 comparison = c(1, 2), max.dataset = 2,
                 remove.isolate = TRUE, angle.x = 45)

# 某条通路（如 COMPLEMENT）在两组间的差异 chord 图
netVisual_chord_gene(object.list$a3, signaling = "COMPLEMENT", title.name = "COMPLEMENT - a3")
netVisual_chord_gene(object.list$a4, signaling = "COMPLEMENT", title.name = "COMPLEMENT - a4")




df <- down

# 确保因子顺序（可选：按 diff 排序使图形更美观）
df$interaction_name_2.y <- factor(df$interaction_name_2.y, 
                                  levels = unique(df$interaction_name_2.y[order(df$diff)]))

# 绘制 Dotplot
ggplot(df, aes(x = group.names.x, 
               y = interaction_name_2.y, 
               color = diff)) +
  
  # 绘制点，设置点大小为 10
  geom_point(size =5) +
  
  # 设置颜色渐变：从白色到 #89ccc0
  # 由于 diff 值为负数，使用 scale_color_gradient 的 low 和 high 参数
  scale_color_gradient(low = "#edf7f5", 
                       high = "#89ccc0",
                       name = "diff") +
  
  # 主题设置
  theme_minimal() +
  
  # 自定义主题细节
  theme(
    # 轴标签
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    axis.text.y = element_text(size = 8),
    axis.title = element_text(size = 12, face = "bold"),
    
    # 图例
    legend.position = "right",
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 8),
    
    # 面板背景
    panel.grid.major = element_line(color = "grey90", linewidth = 0.3),
    panel.grid.minor = element_blank(),
    
    # 标题
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold")
  ) +
  
  # 轴标签
  labs(x = "Group", 
       y = "Interaction Name",
       title = "Dotplot: Interaction by Group") +
  
  # 调整坐标轴
  scale_x_discrete(expand = expansion(add = 0.5)) +
  scale_y_discrete(expand = expansion(add = 0.3))


