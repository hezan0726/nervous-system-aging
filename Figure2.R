library(DESeq2)
library(dplyr)
library(tidyr)
meta <- data[, 1:4]
count_data <- data[, -c(1:4)]
count_matrix <- as.matrix(t(count_data))  # 转置：行=基因，列=样本
colnames(count_matrix) <- meta$sample
all(colnames(count_matrix) == meta$sample)  # 应为 TRUE
tissues <- unique(meta$tissue)
tissues
comparisons <- list(
  c("A4", "A3"),
  c("A3", "A2"),
  c("A2", "A1")
)
all_results <- list()
for(tissue in tissues) {
  
  cat("\n========== 分析组织:", tissue, "==========\n")
  
  
  tissue_meta <- meta %>% filter(tissue == !!tissue)
  tissue_counts <- count_matrix[, tissue_meta$sample]
  
  
  print(table(tissue_meta$group))
  
  # 只保留至少2个样本的组（DESeq2要求）
  group_counts <- table(tissue_meta$group)
  valid_groups <- names(group_counts[group_counts >= 2])
  
  if(length(valid_groups) < 2) {
    cat("跳过：该组织有效分组不足\n")
    next
  }
  
  # 过滤只保留有效组的样本
  tissue_meta <- tissue_meta %>% filter(group %in% valid_groups)
  tissue_meta$group <- factor(tissue_meta$group, levels = valid_groups)
  tissue_counts <- tissue_counts[, tissue_meta$sample]
  
  # 构建 DESeq2 对象
  dds <- DESeqDataSetFromMatrix(
    countData = round(tissue_counts), 
    colData = tissue_meta,
    design = ~ group+sex  
  )
  dds <- DESeq(dds)
  
  # 提取各组比较结果
  for(comp in comparisons) {
    
    # 检查该比较的两个组是否都存在
    if(!(comp[1] %in% valid_groups) | !(comp[2] %in% valid_groups)) {
      cat("  跳过比较:", paste(comp, collapse=" vs "), "- 组不存在\n")
      next
    }
    
    # 提取结果 (contrast: 前者 vs 后者, 即 log2FC = group1/group2)
    res <- results(dds, contrast = c("group", comp[1], comp[2]))
    
    # 整理结果
    res_df <- as.data.frame(res) %>%
      mutate(
        gene = rownames(res),
        tissue = tissue,
        comparison = paste(comp[1], "vs", comp[2], sep = "_"),
        sig = case_when(
          padj < 0.05 & log2FoldChange > 0.5 ~ "Up",
          padj < 0.05 & log2FoldChange < -0.5 ~ "Down",
          TRUE ~ "Not_sig"
        )
      ) %>%
      select(gene, tissue, comparison, everything())
    
    # 保存
    result_name <- paste(tissue, paste(comp, collapse = "_vs_"), sep = "_")
    all_results[[result_name]] <- res_df
    
    # 输出统计
    cat("  ", comp[1], "vs", comp[2], ":", 
        sum(res_df$sig == "Up", na.rm = TRUE), "Up,",
        sum(res_df$sig == "Down", na.rm = TRUE), "Down\n")
  }
}

combined_results <- bind_rows(all_results)

# 查看总体统计
table(combined_results$tissue, combined_results$comparison, combined_results$sig)
combined_results=na.omit(combined_results)
combined_results$change = as.factor(ifelse(combined_results$padj < 0.05 & abs(combined_results$log2FoldChange) >= 0.5
                                           , ifelse(combined_results$log2FoldChange> 0.5 ,'Upregulated','Downregulated'),'Notsig'))
tissue_order <- c('Prefrontal_cortex','Cortex_frontal_lobe',
                  'Cortex_parietall_lobe','Cortex_occipital_lobe','Temporal_lobe',
                  'Frontal_lobe_nuclear_group','Occipital_lobe_nuclear_group','Hippocampus',
                  'Cerebellum','Brain_stem','Spinal_cord',
                  'Dorsal_root_ganglion','Upper_limb_median_nerve','Lower_limbs_sciatic_nerve')

df$tissue <- factor(df$tissue, levels = tissue_order)

df$comparison <- factor(df$comparison, levels = c("A2_vs_A1", "A3_vs_A2", "A4_vs_A3"))
fills <- c("Downregulated" = "#89ccc0", "Upregulated" = "#e287aa")
plot_data <- df %>%
  filter(change != "Notsig") %>%  # 只保留显著差异基因
  group_by(tissue, comparison, change) %>%
  summarise(Freq = n(), .groups = "drop") %>%
  # 确保所有组合都存在（缺失的补0）
  complete(tissue, comparison, change, fill = list(Freq = 0))
ggplot(plot_data, aes(x = tissue, y = Freq, fill = change)) +
  geom_bar(stat = "identity", position = "stack", width = 0.9) +
  
  # 分面：按 comparison 分三组
  facet_wrap(~ comparison, ncol = 3) +
  
  # 颜色设置
  scale_fill_manual(values = fills,
                    name = "",
                    breaks = c("Upregulated", "Downregulated"),  # 图例顺序
                    labels = c("Upregulated", "Downregulated")) +
  
  # 坐标轴标签
  xlab("") +
  ylab("DEG number") +
  
  # 主题设置
  theme_classic() +
  theme(
    # 图例
    legend.position = 'right',
    legend.title = element_blank(),
    legend.key.size = unit(0.5, "cm"),
    legend.text = element_text(size = 10),
    
    # X轴文字旋转
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 9),
    axis.text.y = element_text(size = 10),
    
    # 分面标题
    strip.background = element_rect(fill = "grey90", color = NA),
    strip.text = element_text(size = 11, face = "bold"),
    
    # 其他
    panel.spacing = unit(1, "lines"),
    plot.margin = margin(10, 10, 10, 10)
  )

dat <- as.data.frame(prop.table(table(df$comparison)))
colnames(dat) <- c('celltype','ratio')
dat$counts <- table(df$comparison)

dat$angle <- dat$ratio*360/2+c(0,cumsum(dat$ratio*360)[-nrow(dat)])
dat$xlabel <- sinpi(dat$angle/180)*1.5
dat$ylabel <- cospi(dat$angle/180)*1.5
dat$label <- paste0(round(dat$ratio*100,1),'%')

ggplot()+
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.ticks = element_blank(),
        axis.text.y = element_blank(),
        axis.text.x = element_blank(),
        legend.title=element_blank(), 
        panel.border = element_blank(),
        panel.background = element_blank())+
  xlab("")+
  ylab('')+
  geom_arc_bar(data=dat,
               stat = "pie",
               aes(x0=0,y0=0,r0=1,r=2,
                   amount=ratio,
                   fill=celltype))+
  annotate('text',x=dat$xlabel,y=dat$ylabel,label=dat$label)

#deswan
library(DEswan)
data=GetAssayData(sobj,slot = 'count')
data <- data %>%
  t() %>%
  as_tibble(rownames = "sample")
data$age<- meta$age[match(data$sample, meta$sample)]
data <- data %>% dplyr::select(sex,tissue, everything())
data=as.data.frame(data)
tissues <- unique(data$tissue)
results_list <- list()  
for (ts in tissues) {
  sub=subset(data,data$tissue==ts)
  
  res=DEswan(data.df = sub[,5:23219],
             qt = sub[,1],
             window.center =  c(4,5, 10, 11, 12, 16, 17, 18, 19, 20, 21, 22,23),
             buckets.size = 6, covariates = sub[, "gender"] 
  )
  res$tissue <- ts
  results_list[[ts]] <- res
}

sig_results_list <- list()

for (ts in tissues) {
  res <- results_list[[ts]]
  p_mat <- res$p
  
  p_mat$pvalue[is.na(p_mat$pvalue) | is.nan(p_mat$pvalue)] <- 0.05
  p_long <- p_mat %>%
    rename(
      window_center = window.center,
      p_value = pvalue
    ) %>%
    group_by(window_center) %>%
    mutate(
      q_value = p.adjust(p_value, method = "BH"),
      tissue = ts
    ) %>%
    ungroup() %>%
    filter(q_value < 0.05)  # 筛选显著
  
  sig_results_list[[ts]] <- p_long
}

sig_results_all <- bind_rows(sig_results_list)

sig_summary <- sig_results_all %>%
  group_by(tissue, window_center) %>%
  summarise(
    n_sig_genes = n(),
    .groups = "drop"
  )

coef_results_list <- list()
for (ts in tissues) {
  res <- results_list[[ts]]
  coef_mat <- res$coeff
  
  coef_long <- coef_mat %>%
    rename(
      window_center = window.center
    ) %>%
    group_by(window_center) %>%
    mutate(
      window_center = as.numeric(window_center),
      tissue = ts
    ) 
  coef_results_list[[ts]] <- coef_long
}

coef_results_all <- bind_rows(coef_results_list)

ggplot(sig_summary, aes(x = window_center, y = n_sig_genes, color = tissue)) +
  geom_line(linewidth = 1) +
  geom_point(size = 3) +
  facet_wrap(~ tissue, scales = "free_y", ncol = 4) +
  
  theme_bw(base_size = 12) +
  theme(
    legend.position = "none",
    strip.background = element_rect(fill = "lightblue"),
    strip.text = element_text(face = "bold")
  )


heatmap_mat <- sig_summary %>%
  pivot_wider(
    id_cols = tissue,
    names_from = window_center,
    values_from = n_sig_genes,
    values_fill = 0
  ) %>%
  tibble::column_to_rownames("tissue") %>%
  as.matrix()

# 绘制热图
pdf("DEswan_sig_genes_heatmap.pdf", width = 10, height = 8)
pheatmap(
  heatmap_mat,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  color = colorRampPalette(c( "#89ccc0","white", "#e287aa"))(100),
  main = "DEswan: 各组织-年龄窗口显著基因数热图",
  fontsize_row = 10,
  fontsize_col = 10,
  display_numbers = TRUE,
  number_format = "%.0f"
)
dev.off()

#coef_results_all <- coef_results_all%>%group_by(tissue)%>%dplyr::arrange(desc(coefficient))
res_slt <- coef_results_all[coef_results_all$window_center==18,]%>%filter(!grepl('^ENSMFAG',variable ))
res_slt<- res_slt%>%group_by(tissue)%>%top_n(n = -20, wt = coefficient)%>%arrange(desc(coefficient))
res_slt <- res_slt %>%
  group_by(tissue) %>%
  mutate(ord = row_number()) 

ggplot(res_slt, aes(x = coefficient, y = ord)) +
  geom_point(aes(size = abs(coefficient)), shape = 19, color = '#d64a95') +
  scale_y_reverse() +
  scale_radius(range = c(1, 9), limits = c(0.3, 1.8)) +
  geom_text_repel(aes(label = variable), max.overlaps = 50) +
  facet_wrap(~tissue, scales = "free_x", ncol = 7) +
  theme(
    plot.background = element_rect(fill = NA, colour = NA),
    panel.border = element_rect(fill = NA, colour = NA),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_blank(),
    panel.background = element_rect(fill = NA, colour = 'black'),
    plot.title = element_blank(),
    axis.line.x = element_line(color = 'black'),      # 只保留横轴线
    axis.line.y = element_line(color = 'black'),                     # 纵轴仍无轴线
    axis.ticks.x = element_line(color = 'black'),      # 只保留横刻度线
    axis.ticks.y = element_line(color = 'black'),                    # 纵轴仍无刻度线
    axis.text.x = element_text(color = 'black'),
    axis.text.y = element_text(color = 'black'),
    axis.title = element_blank()
  )

GO <- enrichGO(res_slt$variable, OrgDb = "org.Hs.eg.db", ont="BP",keyType='SYMBOL')


library(ggplot2)
library(dplyr)
library(ggrepel)

# ========== 1. 准备数据：筛选每个组织 coefficient ± 各前5 的基因 ==========
color=c('#209ec4','#76c4d9','#6bbdad','#c4ae84','#239e60','#89c8a9',
        '#e68c4e','#eebd97','#c4454f','#d26d60',
        '#7a7887','#5e7b81',
        '#bee6e8','#ece399')
res_slt$tissue=factor(res_slt$tissue,levels = c('Prefrontal_cortex','Cortex_frontal_lobe','Cortex_parietall_lobe',
                                                'Cortex_occipital_lobe','Temporal_lobe','Frontal_lobe_nuclear_group',
                                                'Occipital_lobe_nuclear_group','Hippocampus',
                                                'Cerebellum','Brain_stem','Spinal_cord',
                                                'Dorsal_root_ganglion','Upper_limb_median_nerve','Lower_limbs_sciatic_nerve'),ordered = T )
# 按 tissue 分组，分别取 coefficient 最高的5个和最低的5个
top_labels <- res_slt %>%
  group_by(tissue) %>%
  arrange(coefficient) %>%
  slice(c(1:5, (n()-4):n())) %>%  # 最低的5个 + 最高的5个
  ungroup()


ggplot(res_slt) +
  # 彩色散点（所有点）
  geom_jitter(aes(tissue, coefficient, color = tissue),
              size = 1, width = 0.4, alpha = 0.6) +
  
  # 分组方块（底部色块）
  # geom_tile(aes(tissue, 0, fill = tissue),
  #          height = 0.2,
  #         color = "black",
  #        alpha = 1,
  #       show.legend = FALSE,
  #      width = 0.85) +
  
  # 组织名称文字（每个组织只显示一次）
  #geom_text(data = res_slt %>% distinct(tissue, .keep_all = TRUE), 
  #         aes(tissue, 0, label = tissue),
  #        size = 3,
  #       color = "black") +
  
  # 基因标签：只显示 ± 前5 的基因
  geom_text_repel(
    data = top_labels,  # ← 只传入筛选后的数据
    aes(tissue, coefficient, label = variable),  # ← 用 variable 或 label 列
    size = 3,
    max.overlaps = Inf,
    box.padding = 0.3,
    point.padding = 0.3,
    segment.size = 0.2
  ) +
  
  # 颜色设置
  scale_fill_manual(values = color) +
  scale_color_manual(name = "Tissue", values = color) +
  
  # 主题
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, vjust = 0.5, hjust = 1),
    axis.title.x = element_blank(),
    legend.position = "none"  # 图例冗余，因为x轴已有标签
  ) +
  labs(y = "Coefficient")

#scfea


conda activate scfea

# 切换到 scFEA 目录
cd /data/home/software/scFEA

# 创建输出目录（如果不存在）
mkdir -p /dellstorage09/database/scFEA/output

# 运行 scFEA
python src/scFEA.py \
--data_dir /data/home/software/scFEA/data \
--input_dir /dellstorage09/database/scFEA/input \
--test_file metabolism_exp.csv \
--moduleGene_file module_gene_m168.csv \
--stoichiometry_matrix cmMat_c70_m168.csv \
--cName_file cName_c70_m168.csv \
--sc_imputation False \
--output_flux_file /dellstorage09/database/scFEA/output/bulk_flux.csv \
--output_balance_file /dellstorage09/database/scFEA/output/bulk_balance.csv








