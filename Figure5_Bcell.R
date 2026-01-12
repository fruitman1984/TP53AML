# 1) B_plasma subset + clustering-----
seurat_Bcell <- subset(seurat_normal, celltype %in% c('B','Plasma'))
seurat_Bcell <- subset(seurat_Bcell,nFeature_RNA > 500 & nFeature_RNA < 5000 & nCount_RNA > 1000 & percent.mt < 10 & scDblFinder.class == 'singlet')

seurat_Bcell@assays$RNA$scale.data <- NULL
seurat_Bcell <- JoinLayers(seurat_Bcell)

seurat_Bcell<- split(seurat_Bcell,f=seurat_Bcell$orig.ident)

seurat_Bcell<- NormalizeData(seurat_Bcell,normalization.method="LogNormalize",scale.factor=10000)
seurat_Bcell <- FindVariableFeatures(seurat_Bcell,nfeatures = 2000)
seurat_Bcell <- ScaleData(seurat_Bcell,vars.to.regress =c("nCount_RNA","percent.mt")) 

seurat_Bcell <- FindNeighbors(seurat_Bcell, reduction = "integrated.rpca", dims = 1:50,k.param = 20)
seurat_Bcell <- FindClusters(seurat_Bcell, resolution = 0.8)
seurat_Bcell <- RunUMAP(seurat_Bcell, dims = 1:50, reduction = "integrated.rpca", reduction.name = "umap")
DimPlot(seurat_Bcell,group.by='seurat_clusters',label = T,split.by = 'Group')

seurat_Bcell <- JoinLayers(seurat_Bcell)
Bcell_markers <- FindAllMarkers(seurat_Bcell,only.pos = T,min.pct = 0.1)
write.csv(Bcell_markers,file = 'Bcell_markers.csv')

Idents(seurat_Bcell) <- 'seurat_clusters'
Major.idents <- c("B1_IGHM_naive","B2_IGHG1_memory","B3_IGHA1_memory","Plasmablast_MKI67",
                  "Plasma1_IGHG3","Plasma2_SDC1","Plasma3_MZB1","Plasma4_CXCL8")
length(Major.idents)
names(Major.idents) <- levels(seurat_Bcell)
seurat_Bcell <- RenameIdents(seurat_Bcell, Major.idents)
seurat_Bcell@meta.data$celltype2 <- Idents(seurat_Bcell)
seurat_Bcell@meta.data$celltype2 <- factor(seurat_Bcell@meta.data$celltype2,
                                           levels = c("B1_IGHM_naive","B2_IGHG1_memory","B3_IGHA1_memory","Plasmablast_MKI67",
                                                      "Plasma1_IGHG3","Plasma2_SDC1","Plasma3_MZB1","Plasma4_CXCL8"))
Idents(seurat_Bcell) <- 'celltype2'
DimPlot(seurat_Bcell)
saveRDS(seurat_Bcell,file = 'seurat_Bcell.rds')

# 2) Marker dotplot + UMAP-----
b_colors <- c(
  "B1_IGHM_naive" = '#4490c4',  
  "B2_IGHG1_memory" = '#61bada', 
  "B3_IGHA1_memory" = '#3ca0cf', 
  "Plasmablast_MKI67" = '#CE93D8', 
  "Plasma1_IGHG3" = '#9FA8DA',  
  "Plasma2_SDC1" = '#F8BBD0', 
  "Plasma3_MZB1" = '#D1C4E9',  
  "Plasma4_CXCL8" = '#EF9A9A'  
)
DimPlot(seurat_B,label = T,reduction = 'umap', group.by = 'celltype2',cols =b_colors)
ggsave('./umap.pdf',width = 5,height = 5)
#Dotplot
markers <- FindAllMarkers(seurat_B, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
list_genes <- list(
  '1'=c('CD79A','CD79B','IGHG1','IGHM','IGHA1','JCHAIN'),
  'B1_IGHM_naive'=c('TCL1A','IL4R'),
  'B2_IGHG1_memory'=c('COTL1','SPIB'),
  'B3_IGHA1_memory'=c('REL', 'CCR7','	ITPR1'),
  'Plasmablast_MKI67' = c("MKI67", "BIRC5",'RRM2'),
  'Plasma1_IGHG3'=c('HSPA1A','DNAJB1', 'HES1'),
  'Plasma2_SDC1' = c('SDC1','IGKV4-1','IGHA2'),
  'Plasma3_MZB1'=c('MZB1' ,'IGHD','PDIA4'),
  'Plasma4_CXCL8' = c('CXCL8','SOX4' ,'MT2A'))
DotPlot(
  seurat_B, 
  features = list_genes, 
  #cols = c('navy','firebrick3'), 
  #group.by = 'sub_tumor1',
  cluster.idents = FALSE
) + 
  scale_color_gradient2(midpoint=0, low="darkgreen", mid="gray95",high="#A50026")+
  theme(
    panel.border = element_rect(color = "black"),
    panel.spacing = unit(1, "mm"),
    strip.text = element_blank(),
    strip.placement = 'outside',
    axis.line = element_blank(),
    axis.text.x = element_text(angle = 90, hjust = 1)
  ) + 
  labs(x = "", y = "")
ggsave('./fig/dotplotb.pdf',width = 10,height = 4,dpi=300)

save(list_genes,file = './markerB.RData')

#3) Function genes-----
B_markers<-list(
  naive=c('TCL1A','ELF2','YBX3'),
  interferon=c('IFIT3','IFI44L','STAT1'),
  plasma=c('SDC1','IGHG1','JCHAIN'),
  MHC_regulation=c('CD74', "HLA-DOB", "HLA-DQA2"),
  BCR_signaling=c('MS4A1','CD22','SWAP70','LCP1'),
  costimulation=c("CD40",'BCL6','NFKB1'),
  cell_cycle=c('PCNA','MKI67','CDK1','CDC20')
)
chemokine=c('CCL4','CCL5','IL16')
combined<- c()
for (name in names(B_markers)) {
  vector<-B_markers[[name]]
  names(vector)<-rep(names(B_markers[name]),length(vector))
  combined<-c(combined,vector)
}

matrix <- AverageExpression(seurat_B,
                            assays = 'RNA',
                            features = combined,
                            group.by = 'celltype2',
                            slot = 'data')
matrix <- as.data.frame(matrix$RNA)
celltype<-colnames(matrix)
matrix<-t(apply(matrix,1,scale))
colnames(matrix)<-celltype
colnames(matrix)<-gsub("-", "_", colnames(matrix))
matrix<-as.matrix(t(matrix))
rownames(matrix)<-factor(rownames(matrix),
                         levels =c("B1_IGHM_naive","B2_IGHG1_memory","B3_IGHA1_memory","Plasmablast_MKI67",
                                   "Plasma1_IGHG3","Plasma2_SDC1","Plasma3_MZB1","Plasma4_CXCL8"))

matrix<-matrix[,match(combined,colnames(matrix))]
matrix<-as.matrix(matrix)
library(ComplexHeatmap)
library(circlize)
col = colorRamp2(breaks = c(-2, 0, 2), colors = c('#3b6aa7', '#fdfdf1', '#cc3028'))
pdf("./heatmapB.pdf", width = 8, height = 3)
Heatmap(matrix = matrix,
        name = 'scaled expression',
        cluster_columns = F,
        column_split = names(combined),
        cluster_rows=T,
        col=col,
        column_title_gp = gpar(fill = c('#f0bed7', '#69dd96', '#77a1ec', "#93BCA3", '#e59f2d','#ddca91','#ca9fff','#86c2d7'),
                               border=F,
                               col='white',
                               lwd=4),
        rect_gp = gpar(col = "white", lwd = 2),
        column_gap = unit(2, 'mm'),
        border = F)
dev.off()

#4)differential expression and gsea-------
packageVersion('Seurat')
library(tidyverse)
library(dplyr) 
library(Seurat)
#library(ggraph)
library(ggrepel)
library(patchwork)
library(data.table)
seurat_B <- readRDS('seurat_Bcell.rds')
Idents(seurat_B) <- 'celltype2'
DefaultAssay(seurat_B) <- 'RNA'
future::plan('multisession',workers=1)
#options(future.globals.maxSize = 30000 * 1024^2)
markers_all <- data.frame()
# Idents(Tcell) <- 'celltype2'
for (i in unique(seurat_B$celltype2)) {
  markers <- FindMarkers(object = seurat_B,ident.1 = i,min.pct = 0.15,
                         logfc.threshold = 0,group.by = 'celltype2')
  markers$gene <- rownames(markers)
  markers$celltype <- i
  markers_all <- rbind(markers_all,markers)
}
write.csv(markers_all,file = 'markers_Bcell_celltype.csv')

library(fgsea)
library(data.table)
library(ggplot2)
library(clusterProfiler)

run_fgsea2 <- function(data = Tcell,ident='celltype2'){
  pathways <- c(gmtPathways("c2.cp.kegg.v2023.1.Hs.symbols.gmt"),
                gmtPathways("c2.cp.reactome.v2023.1.Hs.symbols.gmt"),
                gmtPathways("c5.go.bp.v2023.1.Hs.symbols.gmt"),
                gmtPathways("h.all.v2023.1.Hs.symbols.gmt")
  )
  Idents(data) <- ident
  celltype <- unique(Idents(data)) %>% sort() %>% as.character()
  fgsea_list <- list()
  library(future)
  plan("multisession", workers = 1)
  for (i in celltype) {
    print(i)
    marker <- FindMarkers(data,ident.1 = i,logfc.threshold = 0,min.pct = 0.15,group.by = ident)
    marker$gene <- rownames(marker)
    write.csv(marker,paste0('marker_',i,'_dge.csv'))
    marker <- subset(marker,p_val_adj<0.05)
    geneList <- marker$avg_log2FC
    names(geneList) = rownames(marker)
    geneList = sort(geneList, decreasing = TRUE)
    ### fgsea
    fgseaRes <- fgsea(pathways,geneList, minSize=3, maxSize=500,nperm = 10000)
    fgsea_list[[i]] <- fgseaRes
    outputpath <- paste0("./",i, "_fgsea.tsv")
    fwrite(fgseaRes,outputpath,sep="\t", sep2=c("", " ", ""), nThread = 2)
  }
  return(fgsea_list)
  #plan("sequential")
}
seurat_B_celltype_fgsea <- run_fgsea2(data = seurat_B,ident='celltype2')
files <- list.files(pattern = "\\.tsv$")
merged_df <- data.frame()
for (file in files) {
  df <- read.table(file, header = TRUE, sep = "\t")
  celltype <- gsub("\\_fgsea.tsv$", "", file)
  df$celltype <- celltype
  merged_df <- rbind(merged_df, df)
}
write.csv(merged_df,file = 'Bcell_fgsea_celltype.csv',row.names = F)

#5)kernel------
source("umap_kernel.R")
library(tidyr)
library(tidyverse)
library(dplyr)
library(rlang)
plot_data_sub<- FetchData(seurat_B,vars=c("umap_1","umap_2","celltype2","Group")) 
plot_data_sub<- plot_data_sub%>% mutate(umapscaled_1 = scales::rescale(umap_1),
                                        umapscaled_2 = scales::rescale(umap_2))
kernel_tbl <- kde2d_contrast(
  data_tbl = plot_data_sub,
  x = umap_1, y =umap_2 , kernel_group = Group,
  kernel_subsets_a = c("TP53_mut"), kernel_subsets_b = c("TP53_wt")
) %>%
  filter(value.x > 0.001 & value.y > 0.001)

rdbu <- rev(RColorBrewer::brewer.pal(7, "RdBu"))

plot_data_label <- plot_data_sub %>% 
  group_by(celltype2) %>% 
  summarise(UMAP_1 = median(umap_1),
            UMAP_2 = median(umap_2),
            umapscaled_1 = median(umapscaled_1),
            umapscaled_2 = median(umapscaled_2))# %>% 
# mutate(celltype2 = as.numeric(cluster_label_sub))
kernel_umap <- ggplot() +
  ggrastr::geom_point_rast(aes(umapscaled_1, umapscaled_2), color = "grey80", size = 0.01, alpha = 0.02,
                           data = plot_data_sub,
                           raster.dpi = 50) +
  ggrastr::geom_point_rast(aes(x, y, color = value_quenched), data = kernel_tbl, size = 0.01, 
                           raster.dpi = 50) +
  geom_point(aes(umapscaled_1, umapscaled_2), color = "white",
             data = plot_data_label, alpha = 0.5, size = 6) +
  geom_text(aes(umapscaled_1, umapscaled_2, label = celltype2), color = "black",
            data = plot_data_label) +
  scale_color_gradientn(colours = rdbu,
                        values = scales::rescale(c(min(kernel_tbl$value_quenched), 0,
                                                   max(kernel_tbl$value_quenched)))) +
  guides(color = guide_colorbar(label.position = "right",
                                title.position = "top",
                                title.hjust = 0,
                                title.vjust = 1,
                                direction = "vertical")) +theme_void()+
  theme(aspect.ratio = 1,
        legend.key.height = unit(0.05, "npc"),
        legend.key.width = unit(0.03, "npc"),
        legend.position = c(1.2, 1),
        legend.justification = c("right", "top"),
        plot.title = element_text(hjust = 0.5, vjust = 0.5, face = "plain", size = 18)) + 
  labs(color = "i") 
kernel_umap
ggsave('kernel_umap_B.pdf',width = 6,height = 4)


#6)wilcox----
library(ggplot2)
library(ggpubr)
library(dplyr)
library(ggh4x)
prop <- prop.table(table(seurat_B$celltype2, seurat_B$orig.ident), margin = 2) %>% 
  as.data.frame()
colnames(prop) <- c("celltype", "orig.ident", "proportion")
prop$group <- ifelse(prop$orig.ident %in% red_ids, 'TP53mut', 'TP53wt')
color_df <- data.frame(
  orig.ident = names(col_sam),
  color = unname(col_sam),
  stringsAsFactors = FALSE)
plot_data_summary <- merge(prop, color_df, by = "orig.ident", all.x = TRUE)
head(plot_data_summary)
class(plot_data_summary$group)
plot_data_summary$group <- factor(plot_data_summary$group,levels = c("TP53wt", "TP53mut"))
ggplot(plot_data_summary, aes(x = group, y = proportion)) +
  geom_boxplot(fill = "white", alpha = 1, outlier.shape = NA, width = 0.6, 
               color = "black", size = 0.7) +
  geom_point(aes(color = color), size = 2,
             position = position_jitter(width = 0.1))+
  scale_y_continuous(labels = scales::percent) + 
  scale_fill_manual(values = c("TP53wt" = "#B3CDE3", "TP53mut" = "#F4C0C0")) +
  scale_color_identity() +  
  # scale_color_manual(values = color) +
  stat_compare_means(method =  "wilcox.test",         
    comparisons = list(c("TP53wt", "TP53mut")), 
    label = "p.format", hide.ns = FALSE,  
    vjust = 1.5,step.increase = 0.01,
    bracket.size = 0.5,tip.length = 0)+
  labs(x = NULL, y = NULL, title = NULL) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.background = element_rect(fill = b_colors),
    legend.position = "none")
ridiculous_strips <- strip_themed(
  background_x = elem_list_rect(fill = c(
    '#4490c4',  '#61bada', '#3ca0cf', '#CE93D8',
    '#9FA8DA',  '#F8BBD0', '#D1C4E9',  '#EF9A9A')),
  text_x = elem_list_text(colour = c("white",'white'),face = c("bold", "bold")))
p1 <- p +facet_wrap2(~celltype, ncol = 4, scales = "free_y", strip = ridiculous_strips)
ggsave('compareB.pdf',width = 6,height = 3.5)

#7)glm----
meta_bm <- seurat_B@meta.data %>%
  select(orig.ident, Group, celltype_merged) %>%
  filter(!is.na(orig.ident), !is.na(Group), !is.na(celltype_merged)) %>%
  mutate(Group = factor(Group, levels = c("TP53_wt","TP53_mut")),
         celltype_merged = factor(celltype_merged, levels = intersect(names(cols_aml), unique(celltype_merged))))

celltypes_all <- levels(droplevels(meta_bm$celltype_merged))
celltypes <- intersect(names(cols_aml), celltypes_all)
meta_bm$celltype_merged <- factor(meta_bm$celltype_merged, levels = celltypes)
sample_totals <- meta_bm %>% group_by(orig.ident) %>% summarise(N = n(), Group = first(Group), .groups = "drop")
mod_bm <- meta_bm %>%
  count(celltype_merged, orig.ident, name = "n_in") %>%
  complete(celltype_merged, orig.ident, fill = list(n_in = 0)) %>%
  left_join(sample_totals, by = "orig.ident") %>%
  mutate(n_out = N - n_in, prop_in = if_else(N > 0, n_in / N, NA_real_))
stats_glm <- mod_bm %>%
  group_by(celltype_merged) %>%
  filter(sum(n_in) > 0) %>%
  do({fit <- glm(cbind(n_in, n_out) ~ Group, family = binomial, data = .)
  co <- summary(fit)$coefficients
  logOR <- unname(coef(fit)["GroupTP53_mut"])
  se <- co["GroupTP53_mut","Std. Error"]
  tibble(pval = co["GroupTP53_mut","Pr(>|z|)"], logOR = logOR, se = se)
  }) %>%ungroup() %>%
  mutate(
    log2FC = logOR / log(2), se_log2 = se / log(2),
    padj = p.adjust(pval, "BH"),
    CI_low = log2FC - 1.96 * se_log2, CI_high = log2FC + 1.96 * se_log2,
    sig = case_when(padj <= 0.001 ~ "***", padj <= 0.01 ~ "**", padj <= 0.05 ~ "*", TRUE ~ ""))
if (!exists("col_sam")) col_sam <- setNames(rep("grey30", length(unique(mod_bm$orig.ident))), unique(mod_bm$orig.ident))
p_glm <- ggplot(stats_glm, aes(x = celltype_merged, y = log2FC, fill = log2FC > 0)) +
  geom_col(width = 0.7, show.legend = FALSE) +
  geom_errorbar(aes(ymin = CI_low, ymax = CI_high), width = 0.2, colour = "black", linewidth = 0.6) +
  geom_hline(yintercept = 0, color = "grey60") +
  geom_text(aes(label = sig), vjust = -0.6, size = 5) +
  scale_fill_manual(values = c(`TRUE`="#CD5C5C", `FALSE`="#4682B4")) +
  labs(x = "Bcell subtype", y = "log2 Odds Ratio (TP53_mut / TP53_wt)",
       title = "Bcell composition differences (celltype_merged)") +
  theme_classic(base_size = 14) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  expand_limits(y = max(stats_glm$CI_high, na.rm = TRUE) + 0.5)
ggsave("Bcell_glm_bar_celltype_merged.pdf", plot = p_glm, width = 7, height = 4)


