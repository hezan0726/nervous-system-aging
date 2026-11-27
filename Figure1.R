library(RColorBrewer)
library(cowplot)
library(dplyr)
library(Matrix)
library(stringr)   
library(Seurat)
library(ggplot2)
sobj<- CreateSeuratObject(counts = all)
sobj@meta.data=data
sobj <- NormalizeData(object = sobj, verbose = FALSE)
sobj<- FindVariableFeatures(object = sobj, selection.method = "vst", nfeatures = 3000)
sobj <- ScaleData(sobj)#缩放和集中data
sobj <- RunPCA(sobj, features = VariableFeatures(object =sobj))

sobj<- FindNeighbors(object = sobj, reduction = "pca")
sobj <- RunUMAP(object = sobj, dims = 1:10)
Idents(sobj)='class'
markers <- FindAllMarkers(
  sobj, 
  only.pos = TRUE, 
  latent.vars = "gender",       
  test.use = "LR"          
)
ggplot(CNS, aes(rank, avg_log2FC,color=avg_log2FC)) + 
  geom_point(size = 5) +
  geom_text(
    data = up[seq_len(10), ], aes(x = rank, y = avg_log2FC, label = gene), 
    hjust = -0.2,color = "black"#size = 4,hjust = 1,xlim=c(600),direction="y",force= 0.5,nudge_x = 0.15,segment.size=0.2,color = "black"
  ) + theme_ArchR() + 
  ylab("Log2FC") +
  xlab("Gene rank") +
  scale_color_gradientn(colors =rev(c("#ffffff","grey")), values = c(0, 1))


organism = 'hsa'   
OrgDb = 'org.Hs.eg.db'

need_DEG <- markers
need_DEG <- need_DEG[,c(2,6)] 
colnames(need_DEG) <- c('log2FoldChange','pvalue')
need_DEG$SYMBOL <- rownames(need_DEG)

df <- bitr(rownames(need_DEG),          
           fromType = "SYMBOL",        
           toType =  "ENTREZID",        
           OrgDb = OrgDb) 
need_DEG <- merge(need_DEG, df, by='SYMBOL') 
geneList <- need_DEG$log2FoldChange
names(geneList) <- need_DEG$ENTREZID
geneList <- sort(geneList, decreasing = T) 
GO_kk_entrez <- gseGO(geneList     = geneList,     
                      ont          = "BP",        
                      OrgDb        = OrgDb,       
                      keyType      = "ENTREZID",            
                      pvalueCutoff = 0.25)  
GO_kk <- DOSE::setReadable(GO_kk_entrez,   
                           OrgDb=OrgDb,             
                           keyType='ENTREZID')

kk_gse_cut <- GO_kk[GO_kk$pvalue<0.05 & GO_kk$p.adjust<0.25 & abs(GO_kk$NES)>1]
kk_gse_cut_down <- kk_gse_cut[kk_gse_cut$NES < 0,]
kk_gse_cut_up <- kk_gse_cut[kk_gse_cut$NES > 0,]
gseaplot2(GO_kk, 
          color = "red", 
          base_size = 20,
          rel_heights = c(1.5, 0.5, 1),
          subplots = 1:3,   
          ES_geom = "line",  
          pvalue_table = T) 
#nmf
library(Seurat)
library(NMF)             
library(ComplexHeatmap)
library(circlize)
library(dplyr)
cpm=edgeR::cpm(data)
sobj <- FindVariableFeatures(sobj, selection.method = "vst", nfeatures = 3000)
hvg <- VariableFeatures(sobj)
expr_hvg <- as.matrix(expr_sparse[hvg, ])
k <- 12   
set.seed(42)
nmf_res <- nmf(expr_hvg, 
               rank = k, 
               method = "brunet", 
               nrun = 1, 
               seed = "nndsvd")
W <- basis(nmf_res)
H <- coef(nmf_res)
df=as.data.frame(W)
df$gene=rownames(df)
df$module <- colnames(df)[1:12][max.col(df[, 1:12])]
top_n <- 100
module_gene_list <- lapply(1:k, function(i) {
  scores <- W[, i]
  names(sort(scores, decreasing = TRUE))[1:top_n]
})
names(module_gene_list) <- paste0("Module_", 1:k)
all_module_genes <- unique(unlist(module_gene_list))

gene_module <- sapply(all_module_genes, function(g) {
  mods <- sapply(1:k, function(i) g %in% module_gene_list[[i]])
  paste0("Module_", which(mods)[1])
})

cell_order <- order(sobj$tissue, sobj$class, sobj$level)
heatmap_expr <- as.matrix(expr_sparse[all_module_genes, cell_order])
anno_tissue <- sobj$tissue[cell_order]
anno_class  <- sobj$class[cell_order]
anno_level  <- sobj$level[cell_order]
tissue_cols <- setNames(rainbow(length(unique(anno_tissue))), unique(anno_tissue))
class_cols  <- setNames(rainbow(length(unique(anno_class))),  unique(anno_class))
level_cols  <- c("cns" = "#E41A1C", "pns" = "#377EBA")
module_cols <- setNames(rainbow(k), paste0("Module_", 1:k))
top_anno <- HeatmapAnnotation(
  tissue = anno_tissue,
  class  = anno_class,
  level  = anno_level,
  col = list(
    tissue = tissue_cols,
    class  = class_cols,
    level  = level_cols
  ),
  annotation_name_side = "left",
  annotation_name_gp = gpar(fontsize = 10),
  height = unit(3, "cm")   # 三行注释总高度
)
gene_order <- order(gene_module)
heatmap_expr <- heatmap_expr[gene_order, ]
gene_module_sorted <- gene_module[gene_order]
left_anno <- rowAnnotation(
  module = gene_module_sorted,
  col = list(module = module_cols),
  show_legend = TRUE,
  annotation_name_gp = gpar(fontsize = 10),
  width = unit(1, "cm")
)
heatmap_zscore <- t(scale(t(heatmap_expr)))
col_fun <- colorRamp2(c(-2, 0, 2), c("#89ccc0", "white", "#e287aa"))
Heatmap(
  heatmap_zscore,
  name = "Z-score",
  top_annotation = top_anno,
  left_annotation = left_anno,
  cluster_rows = F,     
  cluster_columns =F,   
  show_row_names = FALSE,
  show_column_names = FALSE,
  row_title = "NMF Module Genes",
  column_title = "Cells (ordered by Tissue / Class / Level)",
  col = col_fun,
  use_raster = F,      
  raster_quality = 2,
  show_heatmap_legend = TRUE,
  heatmap_legend_param = list(
    title = "Expression",
    direction = "vertical"
  )
)
draw(ht, heatmap_legend_side = "right", annotation_legend_side = "right")
H_df <- as.data.frame(t(H))
colnames(H_df) <- paste0("Module_", 1:k)
H_df$tissue <- sobj$tissue
H_df$class  <- sobj$class
H_df$level  <- sobj$level

module_tissue <- H_df %>%
  group_by(tissue) %>%
  summarise(across(starts_with("Module"), mean)) %>%
  as.data.frame()
rownames(module_tissue) <- module_tissue$tissue
module_tissue$tissue <- NULL

ht2 <- Heatmap(
  as.matrix(module_tissue),
  name = "Mean Activity",
  cluster_rows = TRUE,
  cluster_columns = TRUE,
  row_title = "Tissue",
  column_title = "NMF Modules",
  col = colorRamp2(c(0, max(module_tissue)), c( "white", "#f71470")),
  cell_fun = function(j, i, x, y, width, height, fill) {
    grid.text(sprintf("%.2f", module_tissue[i, j]), x, y, 
              gp = gpar(fontsize = 8))
  }
)
draw(ht2)

module_gene_df <- stack(module_gene_list)
colnames(module_gene_df) <- c("gene", "module")
module_gene_df$module <- as.character(module_gene_df$module)

module_gene_df_unique <- module_gene_df[match(all_module_genes, module_gene_df$gene), ]
rownames(module_gene_df_unique) <- NULL
module_gene_df_ordered <- module_gene_df_unique[
  order(module_gene_df_unique$module, module_gene_df_unique$gene), 
]
rownames(module_gene_df_ordered) <- NULL
write.csv(module_gene_df_ordered,'module_gene_df.csv')
module_gene_list_ordered <- split(module_gene_df_ordered$gene, module_gene_df_ordered$module)
sapply(module_gene_list_ordered, length)
GO <- compareCluster(
  gene ~  module,
  data = module_gene_df_ordered,
  fun = "enrichGO",
  OrgDb = "org.Hs.eg.db",
  ont = "BP",keyType='SYMBOL'
)
#TF
library(decoupleR)
library(dplyr)
library(tibble)
library(tidyr)
library(ggplot2)
library(pheatmap)
library(ComplexHeatmap)
library(circlize)
library(RColorBrewer)


if (is.null(colnames(W))) {
  colnames(W) <- paste0("Module_", 1:ncol(W))
}
if (is.null(rownames(W))) {
  rownames(W) <- hvg  # 你的高变基因名
}

tf_net <- get_collectri(
  organism = 'human',        # 小鼠请改为 'mouse'
  split_complexes = FALSE  # 保留复合物
)

head(tf_net)
tf_acts <- run_ulm(
  mat = W,
  net = tf_net,
  .source = 'source',   
  .target = 'target',   
  .mor = 'mor',         
  minsize = 5           
)
tf_acts=subset(tf_acts,tf_acts$source%in%rownames(W))

head(tf_acts)

tf_mat <- tf_acts %>%
  filter(p_value<0.05)%>%
  pivot_wider(
    id_cols = 'source',
    names_from = 'condition',
    values_from = 'score'
  ) %>%
  column_to_rownames('source') %>%
  as.matrix()
tf_mat[is.na(tf_mat)] <- 0

tf_mat_scaled <- t(scale(t(tf_mat)))
tf_mat_scaled <- scale(tf_mat)
top_n <- 1000

module_gene_list <- lapply(1:6, function(i) {
  scores <- W[, i]
  sorted_idx <- order(scores, decreasing = TRUE)[1:top_n]
  rownames(W)[sorted_idx]
})

names(module_gene_list) <- colnames(W)[1:6]

module_gene_list
all_module_genes <- unique(unlist(module_gene_list))

gene_module <- sapply(all_module_genes, function(g) {
  mods <- sapply(1:k, function(i) g %in% module_gene_list[[i]])
  paste0("Module_", which(mods)[1])
})

gene_module_df <- data.frame(
  gene = all_module_genes,
  module = sapply(all_module_genes, function(g) {
    mods <- sapply(1:k, function(i) g %in% module_gene_list[[i]])
    colnames(W)[which(mods)[1]]
  }),
  stringsAsFactors = FALSE,
  row.names = NULL
)

head(gene_module_df)
library(ggplot2)
library(dplyr)
df_sorted <- df %>%
  arrange(module, score)

df_sorted$label <- paste0(df_sorted$source, " (", df_sorted$module, ")")

df_sorted$label <- factor(df_sorted$label, levels = df_sorted$label)

df_sorted$stars <- ""
df_sorted$stars[df_sorted$p_value < 0.05] <- "*"
df_sorted$stars[df_sorted$p_value < 0.01] <- "**"
df_sorted$stars[df_sorted$p_value < 0.001] <- "***"
ggplot(df_sorted, aes(x = "TF Activity", y = label, fill = score)) +
  geom_tile(color = "white", linewidth = 0.2) +

  geom_text(aes(label = stars), color = "black", size = 3, fontface = "bold") +

  scale_fill_gradient2(
    low = "#89ccc0",      
    mid = "white",    
    high = "#e287aa",  
    midpoint = 0,
    name = "Score"
  ) +
  facet_grid(module ~ ., scales = "free_y", space = "free_y") +
  labs(
    title = "TF Module Activity (ULM)",
    subtitle = "* p<0.05, ** p<0.01, *** p<0.001",
    x = NULL,
    y = NULL
  ) #+
theme_minimal(base_size = 12) +
  theme(
    axis.text.y = element_text(size = 7, face = "bold"),
    axis.text.x = element_blank(),
    strip.text = element_text(face = "bold", size = 11, color = "white"),
    strip.background = element_rect(fill = "#333333", color = NA),
    panel.spacing = unit(0.5, "lines"),
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 10, color = "gray40"),
    legend.position = "right",
    legend.key.height = unit(1.5, "cm")
  )

print(p1)

# 保存
ggsave("tf_activity_heatmap_ulm.pdf", p1, width = 6, height = max(8, nrow(df_sorted) * 0.15))
ggsave("tf_activity_heatmap_ulm.png", p1, width = 6, height = max(8, nrow(df_sorted) * 0.15), dpi = 300)
cat("热图已保存: tf_activity_heatmap_ulm.pdf / .png\n")

