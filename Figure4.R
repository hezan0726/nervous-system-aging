dt = as.data.frame(table(deg$ct,deg$change))
colnames(dt)=c('ct','change','freq')
list=dt%>%dplyr::group_by(change)%>%dplyr::group_split()
sum=as.data.frame(list[[1]]$freq + list[[2]]$freq)
sum$ct=unique(dt$ct)
sum=sum[order(sum$`list[[1]]$freq + list[[2]]$freq`),]
sum <- sum[order(match(sum$ct, order)), ]
dt$change=factor(dt$change,levels=c('UP','DOWN'))
ggplot(dt, aes(x = factor(ct,levels = sum$ct), 
               y = freq, fill = change)) + 
  geom_bar(stat = "identity", alpha = 0.8,width = 0.8) + 
  scale_fill_manual(values = c('#d87363','#7297c3'))+
  coord_polar() 
#mfuzz
Idents(sobj)=sobj$group
avg.all <- NULL
for(ts in c(unique(sobj$celltype))){
  sub=subset(sobj,celltype==ts)
  avg <- as.data.frame(AverageExpression(sub)$RNA)
  colnames(avg)=c('A1','A2','A3','A4-Veh')
  rownames(avg)=paste(ts,rownames(avg),sep='.')
  print(ts)
  avg.all <- rbind(avg.all,avg)
}
dim(avg.all)
df_clean <- avg.all %>% filter(across(where(is.numeric), ~is.finite(.)))
df_clean <- na.omit(df_clean)
dim(df_clean)
library(ClusterGVis)
cm <- clusterData(exp = df_clean[,c(1:4)],
                  cluster.method = "mfuzz",#kmeans
                  cluster.num = 8)
a(object = cm,
  plot.type = "line")


head(df)
df=cm[["wide.res"]]
df$ct=sub('\\..*', '', df$gene)
df$genename=sub('.*\\.', '', df$gene)
colnames(df)=c('gene','A1','A2','A3','A4','cluster','membership')

table(df$cluster)

df%>%
  pivot_longer(A1:A4, names_to = "age", values_to = "exp") %>%
  mutate(age = factor(age, levels = c('A1','A2',"A3",'A4')),
         cluster = factor(cluster)) %>%
  group_by(age, cluster) %>%
  summarise(mean = mean(exp),sd = sd(exp)) %>%
  ungroup() %>%
  ggplot(aes(age, mean, group = cluster)) +
  geom_line(aes(color = cluster), size = 0.5) +ylim(-1.5, 1.5)+
  geom_ribbon(
    aes(x = age,ymax = mean + sd,ymin = mean - sd,fill = cluster),alpha = 0.5) +
  theme_classic() +
  theme(legend.position = "none",) +ylab("Expression changes (Z-scale)") +
  facet_wrap(vars(cluster), scales = "free", nrow =1)
table(df$cluster)

long_data=pivot_longer(df,Sham:D30)
p=ggpubr::ggboxplot(long_data, x='name', y='value', fill = 'name', width = 0.5)+#,facet.by = 'ident'
  #geom_boxplot(width=0.5)+
  scale_fill_manual(values = rep(c('#94d6d4','#d8d3cd','#d58b8a','#86c4e7'),2))+
  ggpubr::stat_compare_means(comparisons = list(c("Sham", "D3"),c('Sham','D10'),c('Sham','D30'),
                                                c("D30", "D3"),c('D30','D10'),c('D30','D3')))+ #, label = "p.signif"
  theme(axis.title.x = element_text(size = 10),axis.title.y = element_text(size = 10),
        axis.text.x = element_text(size=10,angle=90,color = 'black'),axis.text.y = element_text(size=10),
        legend.text=element_text(size=10),legend.title=element_text(size=0))
ggpubr::facet(p,
              facet.by = c('cluster'),
              scales = "free",
              space = "free",
              ncol = 4,
              strip.position = "top",
              panel.labs.font = list(size = 14,color='black'),
              panel.labs.background = list(fill = "grey90", color = "white")  #
)
df$tissue=gsub('\\..*','',df$gene)
tb=as.data.frame(table(df$tissue,df$cluster))
tb$Var1=factor(tb$Var1,levels=c('ImmExN','ExN','ImmInN','InN','Astro','OPC','OL','MG','EC'))
ggplot(tb)+
  geom_bar(aes(Var2, Freq, fill = Var1),
           stat="identity",position="fill") +
  theme(axis.ticks.length=unit(0.5,'cm'))+
  guides(fill=guide_legend(title=NULL))+
  scale_fill_manual(values = c('#629bae','#a5bdc2','#4194c0','#4d78ac','#d25937','#e8968d','#a58ebd',
                               '#a56594','#cf956f'),
                    name = "",
                    guide = guide_legend(ncol = 5,
                                         keywidth = 0.5,
                                         keyheight = 0.5,
                                         reverse = T))+
  xlab("")+
  ylab("Tissue proportion")+
  theme_classic()+
  theme(axis.text.x = element_text(angle = 45, hjust = 1))


df$GeneName=gsub('.*\\.','',df$gene)
GO <- compareCluster(
  GeneName ~  cluster,
  data = df,
  fun = "enrichGO",
  OrgDb = "org.Hs.eg.db",
  ont = "BP",keyType='SYMBOL'
)
GO=GO@compareClusterResult
table(GO$Cluster)
write.csv(GO,'GO_4Pattern.csv')
chose=GO[c(),]
chose$Description <- factor(chose$Description, levels = rev(chose$Description))
ggplot(chose,aes(x=-log10(pvalue),y=Description))+
  geom_bar(stat  = "identity")+
  theme_bw()+
  theme(panel.grid = element_blank(),
        axis.text.x=element_text(angle=90,hjust = 1,vjust=0.5))+
  #scale_color_gradient(low="#fdd2a9",high="#f0a857")+
  labs(x=NULL,y=NULL)


#monocle
library(monocle)

matrix=inn@assays$RNA@data#or counts
matrix=matrix[which(rowSums(matrix) > 10),]
feature_ann<-data.frame(gene_id=rownames(matrix),gene_short_name=rownames(matrix))
rownames(feature_ann)<-rownames(matrix)
fd<-new("AnnotatedDataFrame", data = feature_ann)
sample_ann<- inn@meta.data
rownames(sample_ann)<-colnames(matrix)
pd<-new("AnnotatedDataFrame", data =sample_ann)
monocle_cds<-newCellDataSet(matrix,phenoData =pd,
                            featureData =fd,
                            expressionFamily=negbinomial.size()) #revise by wangzl

monocle_cds <- estimateSizeFactors(monocle_cds) 
monocle_cds <- estimateDispersions(monocle_cds) 

monocle_cds <- detectGenes(monocle_cds, min_expr = 0.1)
expressed_genes <- row.names(subset(fData(monocle_cds),num_cells_expressed >= 10))
diff_celltype <- differentialGeneTest(monocle_cds[expressed_genes,],fullModelFormulaStr = "~celltype") #~Cluster#这句可以改参数
diff_celltype<- diff_celltype[order(diff_celltype$qval),]

ordering_genes <- row.names(diff_celltype[1:250,]) 
monocle_cds <- setOrderingFilter(monocle_cds,ordering_genes = ordering_genes)
monocle_cds <- reduceDimension(monocle_cds, method = 'DDRTree')
monocle_cds <- orderCells(monocle_cds)
plot_cell_trajectory(monocle_cds , color_by = "celltype",show_branch_points=F)
plot_cell_trajectory(monocle_cds , color_by = "Pseudotime")
plot_cell_trajectory(monocle_cds , color_by = "Cluster")

plot_pseudotime_heatmap(cds[ordering_genes,],
                        num_clusters = 3, 
                        cores = 1,return_heatmap=T,
                        show_rownames = T,hmcols=colorRampPalette(rev(brewer.pal(9,'RdBu')))(100))


cds_subset = monocle_cds[og,]
cluster_rows = TRUE
hclust_method = "ward.D2"
num_clusters = 2
hmcols = NULL
add_annotation_row = NULL 
add_annotation_col = NULL
show_rownames = FALSE
use_gene_short_name = TRUE
norm_method = c("vstExprs")
scale_max = 3
scale_min = -3 
trend_formula = "~sm.ns(Pseudotime, df=3)"
return_heatmap = TRUE
cores = 5
save.wd = "./"



num_clusters <- min(num_clusters, nrow(cds_subset))
pseudocount <- 1
newdata <- data.frame(Pseudotime = seq(min(pData(cds_subset)$Pseudotime), 
                                       max(pData(cds_subset)$Pseudotime), length.out = 100))
m <- genSmoothCurves(cds_subset, cores = 1, trend_formula = trend_formula, 
                     relative_expr = T, new_data = newdata)

m.copy <- m
m = m[!apply(m, 1, sum) == 0, ]
norm_method <- match.arg(norm_method)
if (norm_method == "vstExprs" && is.null(cds_subset@dispFitInfo[["blind"]]$disp_func) == 
    FALSE) {
  m = vstExprs(cds_subset, expr_matrix = m)
} else if (norm_method == "log") {
  m = log10(m + pseudocount)
}
m = m[!apply(m, 1, sd) == 0, ]
m = Matrix::t(scale(Matrix::t(m), center = TRUE))
m = m[is.na(row.names(m)) == FALSE, ]
m[is.nan(m)] = 0
m[m > scale_max] = scale_max
m[m < scale_min] = scale_min
heatmap_matrix <- m
row_dist <- as.dist((1 - cor(Matrix::t(heatmap_matrix)))/2)
row_dist[is.na(row_dist)] <- 1
if (is.null(hmcols)) {
  bks <- seq(-3.1, 3.1, by = 0.1)
  hmcols <- blue2green2red(length(bks) - 1)
} else {
  bks <- seq(-3.1, 3.1, length.out = length(hmcols))
}
ph <- pheatmap(heatmap_matrix, useRaster = T, cluster_cols = FALSE, 
               cluster_rows = cluster_rows, show_rownames = F, show_colnames = F, 
               clustering_distance_rows = row_dist, clustering_method = hclust_method, 
               cutree_rows = 2, silent = TRUE, filename = NA, 
               breaks = bks, border_color = NA, color = hmcols)
if (cluster_rows) {
  annotation_row <- data.frame(Cluster = factor(cutree(ph$tree_row, 
                                                       num_clusters)))
} else {
  annotation_row <- NULL
}
if (!is.null(add_annotation_row)) {
  old_colnames_length <- ncol(annotation_row)
  annotation_row <- cbind(annotation_row, add_annotation_row[row.names(annotation_row), 
  ])
  colnames(annotation_row)[(old_colnames_length + 1):ncol(annotation_row)] <- colnames(add_annotation_row)
}
if (!is.null(add_annotation_col)) {
  if (nrow(add_annotation_col) != 100) {
    stop("add_annotation_col should have only 100 rows (check genSmoothCurves before you supply the annotation data)!")
  }
  annotation_col <- add_annotation_col
} else {
  annotation_col <- NA
}
if (use_gene_short_name == TRUE) {
  if (is.null(fData(cds_subset)$gene_short_name) == FALSE) {
    feature_label <- as.character(fData(cds_subset)[row.names(heatmap_matrix), 
                                                    "gene_short_name"])
    feature_label[is.na(feature_label)] <- row.names(heatmap_matrix)
    row_ann_labels <- as.character(fData(cds_subset)[row.names(annotation_row), 
                                                     "gene_short_name"])
    row_ann_labels[is.na(row_ann_labels)] <- row.names(annotation_row)
  } else {
    feature_label <- row.names(heatmap_matrix)
    row_ann_labels <- row.names(annotation_row)
  }
} else {
  feature_label <- row.names(heatmap_matrix)
  if (!is.null(annotation_row)) 
    row_ann_labels <- row.names(annotation_row)
}
row.names(heatmap_matrix) <- feature_label
if (!is.null(annotation_row)) 
  row.names(annotation_row) <- row_ann_labels
colnames(heatmap_matrix) <- c(1:ncol(heatmap_matrix))
ph_res <- pheatmap(heatmap_matrix[, ], useRaster = T, cluster_cols = FALSE, 
                   cluster_rows = cluster_rows, show_rownames = show_rownames, 
                   show_colnames = F, clustering_distance_rows = row_dist, 
                   clustering_method = hclust_method, cutree_rows = num_clusters, 
                   annotation_row = annotation_row, annotation_col = annotation_col, 
                   treeheight_row = 20, breaks = bks, fontsize = 6, color = hmcols, 
                   border_color = NA, silent = TRUE, filename = NA)

save(heatmap_matrix, file = paste0(save.wd, "plot_pseudotime_heatmap_matrix.rdata"))



ph_res$tree_row$labels[ph_res$tree_row$order]


clusters <- cutree(ph_res$tree_row, k = num_clusters)
clustering <- data.frame(clusters)
clustering[,1] <- as.numeric(clustering[,1])
colnames(clustering) <- "Gene_Clusters"
clustering$Gene <- rownames(clustering)
clustering <- clustering[order(clustering$Gene_Clusters,decreasing = F),]
table(clustering$Gene_Clusters)


select.cluster <- 2

select.gene <- subset(clustering, Gene_Clusters %in% select.cluster)$Gene

plot.mat <- heatmap_matrix[select.gene, ]

plot.mat=as.data.frame(plot.mat)
plot.mat$gene=row.names(plot.mat)
plot.mat=plot.mat%>%pivot_longer(1:100,names_to = 'cell',values_to = 'exp')
plot.mat$cell %<>% factor(levels = seq(1, 100 ,1))
plot.mat$group <- "smooth"
ggplot(plot.mat, aes(x = cell, y = exp)) + 
  #geom_line(aes(group = gene)) +
  geom_smooth(aes(group = group))+
  theme_ArchR()

#gene
cds_subset <- cds['MEF2C',]
p1 <-plot_genes_in_pseudotime(cds_subset, color_by = "State")
p2 <-plot_genes_in_pseudotime(cds_subset, color_by = "cell_type")
p3 <-plot_genes_in_pseudotime(cds_subset, color_by = "Pseudotime")
p1|p2|p3

#SCORE
INN <- AddModuleScore(
  object = INN,
  features =list(MODULE$PATTERN1) ,
  ctrl = 5,
  name = 'P1'
)
ggpubr::ggviolin(INN@meta.data, x='group', y='P11', fill = 'group', width = 0.5)+#facet_wrap(~celltype)+
  geom_boxplot(width=0.3)+
  #  scale_fill_manual(values = rep(c('#d8d3cd','#94d6d4','#68a6b5','#05717c'),2))+
  ggpubr::stat_compare_means(comparisons = list(c("A1", "A2"),c("A3", "A2"),c("A3", "A4-Veh")))








