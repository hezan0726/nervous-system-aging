library(clusterProfiler)
library(enrichplot)
library(tidyverse)

library(RColorBrewer)

dat <- as.data.frame(prop.table(table(deg$group)))
colnames(dat) <- c('group','ratio')
dat$counts <- table(df$group)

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

GO <- compareCluster(
  gene ~  tissue,
  data = down,
  fun = "enrichGO",
  OrgDb = "org.Hs.eg.db",
  ont = "BP",keyType='SYMBOL'
)
GO=GO@compareClusterResult
ggplot(chose_term,aes(x=LogP1,y=Description,fill=change))+
  geom_bar(stat  = "identity" )+
 # scale_fill_continuous(low='#f0c5c6', high='#C92322')+
  theme_bw()+
  theme(panel.grid = element_blank())

#snRNA
GO <- compareCluster(
  gene ~  CELLTYPE+group,
  data = SNDEG,
  fun = "enrichGO",
  OrgDb = "org.Hs.eg.db",
  ont = "BP",keyType='SYMBOL'
)
GO %>% 
  pairwise_termsim() %>%
  emapplot(
    showCategory = 100,
    layout = 'kk',
    pie = "count",
    min_edge = 0.2,
    cex_label_category = 2,
    cex_line = 0.5,
    cex_category = 0.8,
    cex_pie2axis = 5,
    legend_n = 5) +
  scale_fill_manual(values = ct_cols) +
  guides(fill = guide_legend(ncol = 2))










