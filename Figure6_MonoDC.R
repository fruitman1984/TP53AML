# 1) Myeloid subset + clustering----
seurat_myeloid <- subset(seurat_normal, celltype %in% c('Mono','DC'))
seurat_myeloid <- subset(seurat_myeloid,nFeature_RNA > 500 & nFeature_RNA < 5000 & nCount_RNA > 1000 & percent.mt < 10 & scDblFinder.class == 'singlet')
seurat_myeloid@assays$RNA$scale.data <- NULL
seurat_myeloid <- JoinLayers(seurat_myeloid)
seurat_myeloid<- split(seurat_myeloid,f=seurat_myeloid$orig.ident)
seurat_myeloid<- NormalizeData(seurat_myeloid,normalization.method="LogNormalize",scale.factor=10000)
seurat_myeloid <- FindVariableFeatures(seurat_myeloid,nfeatures = 2000)
seurat_myeloid <- ScaleData(seurat_myeloid,vars.to.regress =c("nCount_RNA","percent.mt")) 
seurat_myeloid <- FindNeighbors(seurat_myeloid, reduction = "integrated.rpca", dims = 1:50,k.param = 20)
seurat_myeloid <- FindClusters(seurat_myeloid, resolution = 0.8)
seurat_myeloid <- RunUMAP(seurat_myeloid, dims = 1:50, reduction = "integrated.rpca", reduction.name = "umap")
DimPlot(seurat_myeloid,group.by='seurat_clusters',label = T,split.by = 'Group')
seurat_myeloid <- JoinLayers(seurat_myeloid)
myeloid_markers <- FindAllMarkers(seurat_myeloid,only.pos = T,min.pct = 0.1)
write.csv(myeloid_markers,file = 'myeloid_markers.csv')
Idents(seurat_myeloid) <- 'seurat_clusters'
Major.idents <- c("Mono1_LGALS1","Macro_FCGR3A","pDC","cDC2","Mono2_VCAN","Neu1_FCGR3B",
                  "Neu2_CD24","Mono2_VCAN","Mono3_CR1","pDC","Mono3_CR1","cDC1")
length(Major.idents)
names(Major.idents) <- levels(seurat_myeloid)
seurat_myeloid <- RenameIdents(seurat_myeloid, Major.idents)
seurat_myeloid@meta.data$celltype2 <- Idents(seurat_myeloid)
seurat_myeloid@meta.data$celltype2 <- factor(seurat_myeloid@meta.data$celltype2,levels = c(
  'Mono1_LGALS1','Mono2_VCAN','Mono3_CR1','Macro_FCGR3A','Neu1_FCGR3B','Neu2_CD24','cDC1','cDC2','pDC'))
Idents(seurat_myeloid) <- 'celltype2'
DimPlot(seurat_myeloid)
saveRDS(seurat_myeloid,file = 'seurat_myeloid.rds')

# 2) Marker dotplot + UMAP-----
my_colors <- c(
  "Mono1_LGALS1" ='#81D4FA',
  "Mono2_VCAN" = "#B2EBF2",
  "Mono3_CR1" = '#9FA8DA',
  "Macro_FCGR3A" = "#26C6DA",
  "Neu1_FCGR3B" = '#CE93D8',
  "Neu2_CD24" = '#F8BBD0',
  "cDC1" = '#81C784',
  "cDC2" = '#DCE775',
  "pDC" = "#FABF0F"
)
DimPlot(seurat_myeloid,raster = F,label = F,label.box = T,label.color = 'white',reduction = 'umap',
        group.by = 'celltype2',pt.size = 1,
        cols =my_colors,
        repel = T)+ggtitle('') 
ggsave('./umap111.pdf',width = 8,height = 6)

list_genes <- list(
  '1'=c('CD163','CD68','CD14','HLA-DQA1','FCGR3A','FCGR3B'),
  'Mono1_LGALS1'=c('LGALS1','AZU1','F13A1'),
  'Mono2_VCAN'=c('VCAN','GASK1B'),
  'Mono3_CR1'=c('CR1', 'VNN2'),
  'Macro_FCGR3A' = c("CD300E",'MAFB'),
  'Neu1_FCGR3B'=c('MMP8', 'CAMP'),
  'Neu2_CD24' = c('MME','CD24','CXCR2','CXCR1'),
  'cDC1'=c('CLEC9A' ,'CLNK','DNASE1L3'),
  'cDC2' = c('CD1C','MRC1' ,'CD1E'),
  'pDC'=c('LILRA4','IRF8','MZB1')
)

DotPlot(seurat_myeloid, features = list_genes, cluster.idents = FALSE) + 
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
ggsave('dotplotmye.pdf',width = 10,height = 4,dpi=300)

#3)GSEA----
pathwayneed <- c(
  'KEGG_CYTOKINE_CYTOKINE_RECEPTOR_INTERACTION',
  'REACTOME_FCGR_ACTIVATION',
  'REACTOME_FCGR3A_MEDIATED_IL10_SYNTHESIS',
  'REACTOME_INTERLEUKIN_4_AND_INTERLEUKIN_13_SIGNALING',
  'REACTOME_ANTI_INFLAMMATORY_RESPONSE_FAVOURING_LEISHMANIA_PARASITE_INFECTION',
  'GOBP_IMMUNE_RESPONSE_REGULATING_CELL_SURFACE_RECEPTOR_SIGNALING_PATHWAY',
  'REACTOME_FCGAMMA_RECEPTOR_FCGR_DEPENDENT_PHAGOCYTOSIS',
  'GOBP_OXYGEN_TRANSPORT',
  'REACTOME_CYTOPROTECTION_BY_HMOX1',
  'GOBP_MAPK_CASCADE',
  'GOBP_JAK_STAT_CASCADE',
  'GOBP_TGF_BETA_RECEPTOR_SIGNALING_PATHWAY',
  'GOBP_NF_KAPPAB_SIGNALING',
  'GOBP_CELL_CYCLE', 
  'GOBP_APOPTOTIC_PROCESS',
  'GOBP_LIPID_METABOLIC_PROCESS',
  'GOBP_OXIDATIVE_PHOSPHORYLATION',
  'REACTOME_RRNA_PROCESSING'
  
)
data <- read.csv('combined_fgsea.csv')[, -1]
df<-data[data$pathway %in% pathwayneed,]
df$pathway<-factor(df$pathway,levels = rev(pathwayneed))

color_gradient <- colorRampPalette(c( "#3288BD",  "#E6F598", "#F46D43"))(1000)
library(ggh4x)
pair_color <- c(
  "Mono1_LGALS1" ='#81D4FA',
  "Mono2_VCAN" = "#B2EBF2",
  "Mono3_CR1" = '#9FA8DA',
  "Macro_FCGR3A" = "#26C6DA",
  "Neu1_FCGR3B" = '#CE93D8',
  "Neu2_CD24" = '#F8BBD0',
  "cDC1" = '#81C784',
  "cDC2" = '#DCE775',
  "pDC" = "#FABF0F"
)

df$cell_type<-factor(df$cell_type,levels = names(pair_color))
pair_strip <- strip_themed(background_x = elem_list_rect(fill =pair_color[1:length(unique(df$cell_type))]))
#pair_strip1 <- strip_themed(background_x = elem_list_rect(fill =pair_color[1:length(unique(df$path_class))]))

df$significant <- df$pval <= 0.05
library(dplyr)
df <- df %>%mutate(pathway = recode(pathway,
                          'KEGG_CYTOKINE_CYTOKINE_RECEPTOR_INTERACTION'='Cytokine cytokine receptor interaction',
                          "REACTOME_FCGR_ACTIVATION" = "FCGR activation",
                          "REACTOME_FCGR3A_MEDIATED_IL10_SYNTHESIS" = "FCGR3A mediated IL10 synthesis",
                          "REACTOME_INTERLEUKIN_4_AND_INTERLEUKIN_13_SIGNALING" = "IL-4/IL-13 Signaling",
                          'REACTOME_ANTI_INFLAMMATORY_RESPONSE_FAVOURING_LEISHMANIA_PARASITE_INFECTION'='Leishmania_immune_suppression',
                          'GOBP_IMMUNE_RESPONSE_REGULATING_CELL_SURFACE_RECEPTOR_SIGNALING_PATHWAY'='Immune response regulating signaling',
                          'REACTOME_FCGAMMA_RECEPTOR_FCGR_DEPENDENT_PHAGOCYTOSIS'='FCGR dependent phagocytosis',
                          'GOBP_OXYGEN_TRANSPORT'='Oxygen transport',
                          'REACTOME_CYTOPROTECTION_BY_HMOX1'='Cytoprotection by HMOX1',
                          'GOBP_MAPK_CASCADE'='MAPK cascade',
                          'GOBP_JAK_STAT_CASCADE'='JAK STAT cascade',
                          'GOBP_TGF_BETA_RECEPTOR_SIGNALING_PATHWAY'='TGFB receptor signaling',
                          'GOBP_NF_KAPPAB_SIGNALING'='NFKB signaling',
                          'GOBP_CELL_CYCLE'='Cell_cycle', 
                          'GOBP_APOPTOTIC_PROCESS'='Apoptotic process',
                          'GOBP_LIPID_METABOLIC_PROCESS'='Lipid metabolic process',
                          'GOBP_OXIDATIVE_PHOSPHORYLATION'='Oxidative phosphorylation',
                          'REACTOME_RRNA_PROCESSING'='rRNA processing'))
unique(df$pathway)
new_levels <- c(
  "FCGR3A mediated IL10 synthesis",
  "Leishmania_immune_suppression",
  "IL-4/IL-13 Signaling",
  "FCGR activation",
  "FCGR dependent phagocytosis",
  "Immune response regulating signaling",
  "Cytokine cytokine receptor interaction",
  "Cytoprotection by HMOX1",
  "Oxygen transport",
  'rRNA processing',
  'Oxidative phosphorylation',
  'Apoptotic process',
  'MAPK cascade',  
  'JAK STAT cascade', 
  'TGFB receptor signaling',
  'NFKB signaling',
  'Cell_cycle',      
  'Lipid metabolic process'
)
df$pathway <- factor(df$pathway, levels = rev(new_levels))
ggplot(data = df, mapping = aes(x = cell_type, y = pathway)) +
  geom_point(
    mapping = aes(
      fill = NES, size = -log10(pval),color = significant  ),
    shape = 21,stroke = 1) + 
  scale_fill_gradient2(high = '#C388FE', mid = 'white', low = '#77C034',midpoint = -1) +
  scale_color_manual(
    values = c("FALSE" = "white", "TRUE" = "red"))+
  facet_wrap2(
    ~cell_type, 
    scales = "free_x", 
    strip = pair_strip,
    ncol = length(unique(df$cell_type)),
    shrink = TRUE,
    drop = TRUE) +
  theme_minimal() +
  labs(x = NULL, y = NULL, fill = "NES", size = "-lg(Pval)") +
  scale_size_continuous(range = c(4, 8)) +theme(legend.position = "bottom")+
  theme(
    #panel.grid.major = element_line(color = "grey90", linewidth = 0.2),
    panel.grid.minor = element_blank(),
    axis.text.x = element_blank(),
    axis.title.x = element_blank(),
    axis.text.y = element_text(size = 9, color = "black"), 
    axis.title.y = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5))
ggsave('mye_gsea_new1.pdf',width = 12,height = 5)

#4)kernel---------
library(tidyr)
library(tidyverse)
library(dplyr)
library(rlang)
plot_data_sub<- FetchData(seurat_myeloid,vars=c("umap_1","umap_2","celltype2","Group")) 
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

#5)wilcox-----
library(ggplot2)
library(ggpubr)
library(dplyr)
library(ggh4x)
prop <- prop.table(table(seurat_myeloid$celltype2, seurat_myeloid$orig.ident), margin = 2) %>% 
  as.data.frame()
colnames(prop) <- c("celltype", "orig.ident", "proportion")
prop$group <- ifelse(prop$orig.ident %in% red_ids, 'TP53mut', 'TP53wt')
color_df <- data.frame(
  orig.ident = names(col_sam),
  color = unname(col_sam),
  stringsAsFactors = FALSE
)
plot_data_summary <- merge(prop, color_df, by = "orig.ident", all.x = TRUE)
head(plot_data_summary)
class(plot_data_summary$group)
plot_data_summary$group <- factor(plot_data_summary$group,levels = c("TP53wt", "TP53mut"))
p <- ggplot(plot_data_summary, aes(x = group, y = proportion)) +
  #geom_boxplot(aes(fill = group), width = 0.6, outlier.shape = NA) + 
  geom_boxplot(fill = "white", alpha = 1, outlier.shape = NA, width = 0.6, 
               color = "black", size = 0.7) +
  geom_point(aes(color = color), size = 2,
             position = position_jitter(width = 0.1))+
  scale_y_continuous(labels = scales::percent) + 
  scale_fill_manual(values = c("TP53wt" = "#B3CDE3", "TP53mut" = "#F4C0C0")) +
  scale_color_identity() +
  stat_compare_means(
    method =  "wilcox.test", 
    #p.adjust.method = "BH",
    comparisons = list(c("TP53wt", "TP53mut")),label = "p.format", 
    hide.ns = FALSE,vjust = 1.5,step.increase = 0.01,
    bracket.size = 0.5,tip.length = 0 )+
  labs(x = NULL, y = NULL, title = NULL) +theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.background = element_rect(fill = my_colors),
    legend.position = "right")
ridiculous_strips <- strip_themed(
  # Horizontal strips
  background_x = elem_list_rect(fill = c(
    '#81D4FA',"#B2EBF2",'#9FA8DA',
    "#26C6DA",'#CE93D8','#F8BBD0',
    '#81C784','#DCE775',"#FABF0F" )),
  text_x = elem_list_text(colour = c("white",'white'),face = c("bold", "bold"))#,
  #by_layer_x = TRUE
  # Vertical strips
  # background_y = elem_list_rect(
  #   fill = c("gold", "tomato", "deepskyblue")
  # ),
  # text_y = elem_list_text(angle = c(0, 90)),
  # by_layer_y = FALSE
)
p1 <- p +
  facet_wrap2(~celltype, ncol = 5, scales = "free_y", strip = ridiculous_strips)
ggsave('comparemye.pdf',width = 6,height = 4)

#6)glm----
meta_bm <- seurat_myeloid@meta.data %>%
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
  labs(x = "Myeloid subtype", y = "log2 Odds Ratio (TP53_mut / TP53_wt)",
       title = "Myeloid composition differences (celltype_merged)") +
  theme_classic(base_size = 14) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  expand_limits(y = max(stats_glm$CI_high, na.rm = TRUE) + 0.5)
ggsave("Myeloid_glm_bar_celltype_merged.pdf", plot = p_glm, width = 7, height = 4)

#7)GSEA_plot----
celltype<-c( 'Mono3_CR1', 'Neu2_CD24', 'Neu1_FCGR3B')
for(c in celltype){
  markers <- FindMarkers(seurat_myeloid, ident.1 = c, logfc.threshold = 0.001)
  mydata <- data.frame(
    Gene = rownames(markers),
    logFC = markers$avg_log2FC
  ) %>% arrange(desc(logFC))
  genelist <- bitr(mydata$Gene, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = "org.Hs.eg.db") %>% 
    inner_join(mydata, by = c("SYMBOL" = "Gene")) %>% 
    arrange(desc(logFC))
  if (nrow(genelist) == 0) {stop("No genes mapped to ENTREZID. Check gene symbols.")}
  gsea_input <- genelist$logFC
  names(gsea_input) <- genelist$ENTREZID
  gg <- GSEA(gsea_input,
             TERM2GENE = geneset_combined,verbose = FALSE,
             pvalueCutoff = 0.05,pAdjustMethod = "BH",eps = 1e-10)
  head(gg@result)
  output_folder <- paste0("./plot_",c)
  dir.create(output_folder, recursive = TRUE)
  terms <- gg@result$ID
  for (i in 1:length(terms)) {
    term <- terms[i]
    g <- gseaNb(object = gg,geneSetID = term,
                addPval = T,pvalX = 0.5, pvalY = 0.6,
                pCol = 'black', pvalSize = 4,pHjust = 0)
    pdf_file <- file.path(output_folder, paste0(term, ".pdf"))
    pdf(pdf_file, width = 8, height = 6)
    print(g)
    dev.off()}
  save(gg,file = paste0('./plot_Neu1_FCGR3B/',c,'_gsea_celltype.RData'))
}
