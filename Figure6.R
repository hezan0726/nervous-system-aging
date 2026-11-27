#MFUZZ
sobj_astro <- subset(sobj, subset = celltype == "Astro")
Idents(sobj_astro)=sobj_astro$group

avg <- as.data.frame(AverageExpression(sobj_astro)$RNA)
colnames(avg)=c('A1','A2','A3','A4-Veh')

dim(avg.all)
df_clean <- avg.all %>% filter(across(where(is.numeric), ~is.finite(.)))
df_clean <- na.omit(df_clean)
dim(df_clean)
library(ClusterGVis)
cm <- clusterData(exp = df_clean[,c(1:4)],
                  cluster.method = "mfuzz",#kmeans
                  cluster.num = 8)
visCluster(object = cm,
  plot.type = "line")
sobj_astro <- AddModuleScore(
  object = sobj_astro,
  features =list(lipid$GeneList) ,
  ctrl = 5,
  name = 'lipid'
)

#TF module
library(Seurat)
library(decoupleR)
library(dplyr)
library(tibble)
library(tidyr)
library(ggplot2)
library(pheatmap)
library(ggrepel)
library(RColorBrewer)

# 提取 Astro 细胞
sobj_astro <- subset(sobj, subset = celltype == "Astro")

# 查看各组 Astro 细胞数量
table(sobj_astro$group)


net <- get_collectri(organism = 'mouse',   # 请改为你的物种
                     split_complexes = FALSE)

# 查看网络结构
head(net)

mat <- as.matrix()

acts <- run_ulm(mat = mat,
                net = tf_net,
                .source = 'source',
                .target = 'target',
                .mor = 'mor',
                minsize = 5)

# 查看结果结构
head(acts)

acts_mat <- acts %>%
  tidyr::pivot_wider(id_cols = 'source',
                     names_from = 'condition',
                     values_from = 'score') %>%
  tibble::column_to_rownames('source') %>%
  as.matrix()

# 创建新的 assay 并加入 Seurat 对象
sobj_astro[['tfsulm']] <- CreateAssayObject(data = acts_mat)

# 设置为默认 assay
DefaultAssay(sobj_astro) <- "tfsulm"

# 标准化（用于可视化）
sobj_astro <- ScaleData(sobj_astro)
sobj_astro@assays$tfsulm@data <- sobj_astro@assays$tfsulm@scale.data

# ============================================
# 6. 按 group 计算平均 TF 活性
# ============================================
# 提取 TF 活性矩阵
tf_data <- as.matrix(sobj_astro@assays$tfsulm@data)
cell_groups <- sobj_astro$group

# 创建 group-细胞 对应的数据框
df <- as.data.frame(t(tf_data)) %>%
  dplyr::mutate(group = cell_groups) %>%
  tidyr::pivot_longer(cols = -group,
                      names_to = "TF",
                      values_to = "score")

# 按 group 计算每个 TF 的平均活性
tf_mean <- df %>%
  dplyr::group_by(group, TF) %>%
  dplyr::summarise(mean_score = median(score), .groups = "drop") %>%
  tidyr::pivot_wider(id_cols = TF,
                     names_from = group,
                     values_from = mean_score) %>%
  tibble::column_to_rownames("TF") %>%
  as.matrix()

# 查看结果
head(tf_mean)

# ============================================
# 7. 组间差异分析 (以 A1 vs A4-Veh 为例)
# ============================================
# 方法：对每个 TF，使用 Wilcoxon 秩和检验比较两组

# 选择要比较的两组
group1 <- "A3"
group2 <- "A4-Veh"

# 获取两组细胞
cells_g1 <- WhichCells(sobj_astro, expression = group == group1)
cells_g2 <- WhichCells(sobj_astro, expression = group == group2)

# 提取 TF 活性矩阵
tf_mat <- as.matrix(sobj_astro@assays$tfsulm@data)

# 差异分析
diff_results <- lapply(rownames(tf_mat), function(tf) {
  scores_g1 <- tf_mat[tf, cells_g1]
  scores_g2 <- tf_mat[tf, cells_g2]
  
  # Wilcoxon 秩和检验
  test <- wilcox.test(scores_g1, scores_g2)
  
  # 计算 log2FC (以中位数为参考)
  fc <- median(scores_g1) - median(scores_g2)
  
  data.frame(
    TF = tf,
    median_A1 = median(scores_g1),
    median_A4Veh = median(scores_g2),
    log2FC = fc,
    pvalue = test$p.value
  )
}) %>% bind_rows()

# 多重检验校正 (BH)
diff_results$padj <- p.adjust(diff_results$pvalue, method = "BH")

# 标记显著差异的 TF
diff_results <- diff_results %>%
  dplyr::mutate(significance = case_when(
    padj < 0.001 & abs(log2FC) > 0.5 ~ "***",
    padj < 0.01  & abs(log2FC) > 0.5 ~ "**",
    padj < 0.05  & abs(log2FC) > 0.5 ~ "*",
    TRUE ~ "ns"
  ))

# 筛选显著差异的 TF
sig_tfs <- diff_results %>%
  dplyr::filter(padj < 0.05, abs(log2FC) > 0.5) %>%
  dplyr::arrange(padj)

cat("显著差异的 TF 数量:", nrow(sig_tfs), "\n")
head(sig_tfs, 20)

# ============================================
# 8. 可视化 1: 火山图
# ============================================
p_volcano <- ggplot(diff_results, aes(x = log2FC, y = -log10(padj))) +
  geom_point(aes(color = significance), alpha = 0.6, size = 2) +
  scale_color_manual(values = c("***" = "red", "**" = "orange", 
                                "*" = "blue", "ns" = "grey70")) +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", color = "grey50") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey50") +
  geom_text_repel(data = head(sig_tfs, 15),
                  aes(label = TF), size = 3, max.overlaps = 20) +
  labs(title = paste("TF Activity Differential: Astro", group1, "vs", group2),
       x = "log2 Fold Change (Median difference)",
       y = "-log10(adjusted p-value)") +
  theme_bw()

print(p_volcano)

# ============================================
# 9. 可视化 2: 显著 TF 的热图 (各组平均活性)
# ============================================
# 选取 top 显著 TF
top_n <- 30
top_tfs <- head(sig_tfs$TF, top_n)

# 提取这些 TF 在各组的平均活性
heatmap_mat <- tf_mean[top_tfs, ]

# 标准化 (按行 z-score)
heatmap_mat_scaled <- t(scale(t(heatmap_mat)))

# 颜色
colors <- rev(brewer.pal(n = 11, name = "RdBu"))
colors.use <- colorRampPalette(colors = colors)(100)

# 对称 breaks
max_val <- max(abs(heatmap_mat_scaled), na.rm = TRUE)
my_breaks <- c(seq(-max_val, 0, length.out = 51),
               seq(0.01, max_val, length.out = 50))

pheatmap(heatmap_mat_scaled,
         color = colors.use,
         breaks = my_breaks,
         cluster_rows = TRUE,
         cluster_cols = TRUE,
         border_color = "white",
         cellwidth = 30,
         cellheight = 12,
         main = paste("Top", top_n, "Differential TF Activities in Astro"))

# ============================================
# 10. 可视化 3: 特定 TF 在 UMAP 上的活性分布
# ============================================
# 示例：查看最显著的 TF
if (nrow(sig_tfs) > 0) {
  top_tf <- sig_tfs$TF[1]
  
  p_umap <- FeaturePlot(sobj_astro, 
                        features = top_tf,
                        split.by = "group",
                        cols = c("blue", "white", "red"),
                        pt.size = 0.5) +
    labs(title = paste(top_tf, "Activity in Astro cells"))
  
  print(p_umap)
}

# ============================================
# 11. 可视化 4: 小提琴图 (特定 TF 的组间分布)
# ============================================
# 选择 top 10 显著 TF 展示
if (nrow(sig_tfs) >= 10) {
  plot_tfs <- head(sig_tfs$TF, 10)
  
  plot_df <- df %>%
    dplyr::filter(TF %in% plot_tfs) %>%
    dplyr::mutate(TF = factor(TF, levels = plot_tfs))
  
  p_violin <- ggplot(plot_df, aes(x = group, y = score, fill = group)) +
    geom_violin(trim = FALSE, alpha = 0.7) +
    geom_boxplot(width = 0.2, outlier.size = 0.5) +
    facet_wrap(~ TF, scales = "free_y", ncol = 5) +
    labs(title = "Top 10 Differential TF Activities in Astro",
         y = "TF Activity Score (ULM)",
         x = "Group") +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = "none")
  
  print(p_violin)
}

# ============================================
# 12. 保存结果
# ============================================
# 保存差异分析结果
write.csv(diff_results, "Astro_TF_differential_A1_vs_A4Veh.csv", row.names = FALSE)

# 保存带 TF 活性的 Seurat 对象
saveRDS(sobj_astro, "sobj_astro_with_TFactivity.rds")

# ============================================
# 13. 多组比较 (可选：所有组之间的两两比较)
# ============================================
# 如果你需要比较所有组对，可以使用循环
groups <- unique(sobj_astro$group)
group_pairs <- combn(groups, 2, simplify = FALSE)

all_comparisons <- lapply(group_pairs, function(pair) {
  g1 <- pair[1]
  g2 <- pair[2]
  
  cells_1 <- WhichCells(sobj_astro, expression = group == g1)
  cells_2 <- WhichCells(sobj_astro, expression = group == g2)
  
  res <- lapply(rownames(tf_mat), function(tf) {
    s1 <- tf_mat[tf, cells_1]
    s2 <- tf_mat[tf, cells_2]
    test <- wilcox.test(s1, s2)
    data.frame(
      TF = tf,
      group1 = g1,
      group2 = g2,
      median_g1 = median(s1),
      median_g2 = median(s2),
      log2FC = median(s1) - median(s2),
      pvalue = test$p.value
    )
  }) %>% bind_rows()
  
  res$padj <- p.adjust(res$pvalue, method = "BH")
  return(res)
}) %>% bind_rows()

# 查看所有比较中显著差异的 TF
all_sig <- all_comparisons %>%
  dplyr::filter(padj < 0.05, abs(log2FC) > 0.5) %>%
  dplyr::arrange(padj)

cat("所有组对比较中，显著差异的 TF 总数:", nrow(all_sig), "\n")
head(all_sig, 20)





astro_a4 <- subset(sobj_astro, subset = group == "A4-Veh")

# 提取表达矩阵（normalized data）

expr_a4 <- as.matrix(astro_a4@assays$RNA@data)  # Seurat v4

# 筛选 SREBF2 靶基因中在数据里存在的
targets_in_data <- srebf2_targets$target[srebf2_targets$target %in% rownames(expr_a4)]

# 计算 A4-Veh 组中各靶基因的平均表达量
target_expr <- data.frame(
  target = targets_in_data,
  mean_expr = rowMeans(expr_a4[targets_in_data, ]),
  mor = srebf2_targets$mor[match(targets_in_data, srebf2_targets$target)]
) %>%
  dplyr::arrange(desc(mean_expr))



####vKO
library(Seurat)
library(scTenifoldKnk)
library(dplyr)
library(ggplot2)

## ---- 1. 提取表达矩阵 --------------------------------------------------------
# 注意：scTenifoldKnk 要求基因为行、细胞为列
# 推荐用 RNA assay 的原始 counts，让包内部做归一化（qc = TRUE）
DefaultAssay(sobj) <- "RNA"
countMat <- GetAssayData(sobj, assay = "RNA", slot = "counts")
# Seurat v5 请改用：countMat <- GetAssayData(sobj, assay = "RNA", layer = "counts")
# 不要用 SCT assay 的 corrected counts 作为输入

## ---- 2. 选定要分析的细胞群（重要） ------------------------------------------
# 敲除效应是细胞类型特异的，强烈建议在单一细胞类型内做
# 如果 sobj 包含多种细胞类型，先选一个群，例如：
Idents(sobj) <- "celltype"   # 换成你的注释列名
countMat <- countMat[, WhichCells(sobj, idents = "Astro")]

## ---- 3. 确认目标基因存在且有表达 --------------------------------------------
stopifnot("SREBF2" %in% rownames(countMat))
pct <- mean(countMat["SREBF2", ] > 0) * 100
message(sprintf("SREBF2 在 %.1f%% 的细胞中表达", pct))
# 若表达比例过低（如 <5%），结果不可靠，建议换细胞群或放弃

## ---- 4. 控制输入规模（直接决定运行时间） ------------------------------------
# 官方参考：1000 细胞 × 1000 基因约 4 分钟；5000 基因约 3 小时
# 策略：保留高变基因 + 目标基因，基因数控制在 1000~2000
sobj.sub <- CreateSeuratObject(counts = countMat)
sobj.sub <- NormalizeData(sobj.sub, verbose = FALSE)
sobj.sub <- FindVariableFeatures(sobj.sub, nfeatures = 1500, verbose = FALSE)

genes.use <- union(VariableFeatures(sobj.sub), "SREBF2")

# 细胞过多时可下采样（包内部每次构网也会抽样 nCells 个细胞）
set.seed(42)
cells.use <- if (ncol(countMat) > 3000) sample(colnames(countMat), 3000) else colnames(countMat)

countMat.use <- as.matrix(countMat[genes.use, cells.use])
message(sprintf("输入矩阵：%d 基因 × %d 细胞", nrow(countMat.use), ncol(countMat.use)))

## ---- 5. 运行虚拟敲除 ---------------------------------------------------------
set.seed(42)
knkOut <- scTenifoldKnk(
  countMatrix = countMat.use,
  gKO         = "SREBF2",
  qc          = TRUE,
  nc_nNet     = 10,
  nc_nCells   = 5,
  nc_nComp    = 3,
  td_K        = 3,
  nCores      = parallel::detectCores()
)


## ---- 6. 提取并导出差异调控结果 ----------------------------------------------
DR <- knkOut$diffRegulation
# 列含义：gene / distance / Z / FC / p.value / p.adj(BH校正)

DR_sig <- DR %>%
  filter(p.value < 0.05) %>%
  arrange(desc(Z))

cat("显著差异调控基因数：", nrow(DR_sig), "\n")
head(DR_sig, 20)

write.csv(DR,     "scTenifoldKnk_SREBF2_diffRegulation_all.csv", row.names = FALSE)
write.csv(DR_sig, "scTenifoldKnk_SREBF2_diffRegulation_sig.csv", row.names = FALSE)

## ---- 7. 可视化 ---------------------------------------------------------------
# 7.1 类火山图：Z 分数 vs -log10(FDR)
DR_sig$signif <- ifelse(DR_sig$p.value < 0.05, "FDR < 0.05", "NS")
DR_sig$label  <- ifelse(DR_sig$p.value < 0.05 & DR_sig$gene != "SREBF2", DR_sig$gene, NA)

ggplot(DR_sig, aes(x = Z, y = -log10(p.value), color = signif)) +
  geom_point(alpha = 0.6, size = 3) +
  geom_point(data = DR[DR$gene == "SREBF2", ], color = "black", size = 3, shape = 8) +
  ggrepel::geom_text_repel(aes(label = label), size = 3, max.overlaps = 15) +
  scale_color_manual(values = c("FDR < 0.05" = "firebrick", "NS" = "grey70")) +
  theme_classic() +
  labs(title = "scTenifoldKnk virtual KO: SREBF2",
       x = "Z score (differential regulation)", y = "-log10(FDR)")

# 7.2 自我中心（egocentric）敲除网络图：官方配套函数 plotKO
# 红色边=正调控，蓝色边=负调控，饼图节点=富集通路注释
source("https://raw.githubusercontent.com/dosorio/utilities/master/singleCell/plotKO.R")
# 不同版本输出槽名可能为 WT/KO 或 X/Y，先检查：
names(knkOut$tensorNetworks)
# 若非 WT/KO，做个兼容处理：
# knkOut$tensorNetworks$WT <- knkOut$tensorNetworks$X
plotKO(knkOut, gKO = "SREBF2", q = 0.99, nCategories = 20)

## ---- 8. （可选）对显著基因做功能富集 ----------------------------------------
# library(clusterProfiler)
# library(org.Hs.eg.db)   # 小鼠用 org.Mm.eg.db
ego <- enrichGO(DR_sig$gene, OrgDb = 'org.Hs.eg.db', keyType = "SYMBOL", ont = "BP")
# dotplot(ego)



