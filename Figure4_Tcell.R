suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggpubr)
  library(ggh4x)
  library(patchwork)
  library(data.table)
  library(ggrepel)
  library(reticulate)
  library(Rmagic)
  library(monocle3)
  library(pheatmap)
  library(RColorBrewer)
  library(ggbreak)
  library(liana)
  library(rlang)
  library(corrplot)
})

# 1) TNK subset + clustering-----
seurat_TNK <- subset(seurat_normal, celltype %in% c("TNK"))
seurat_TNK <- subset(
  seurat_TNK,
  nFeature_RNA > 500 & nFeature_RNA < 5000 &
    nCount_RNA > 1000 &
    percent.mt < 10 &
    scDblFinder.class == "singlet"
)

seurat_TNK@assays$RNA$scale.data <- NULL
seurat_TNK <- JoinLayers(seurat_TNK)

seurat_TNK <- split(seurat_TNK, f = seurat_TNK$orig.ident)

seurat_TNK <- NormalizeData(seurat_TNK, normalization.method = "LogNormalize", scale.factor = 10000)
seurat_TNK <- FindVariableFeatures(seurat_TNK, nfeatures = 2000)
seurat_TNK <- ScaleData(seurat_TNK, vars.to.regress = c("nCount_RNA", "percent.mt"))

seurat_TNK <- FindNeighbors(seurat_TNK, reduction = "integrated.rpca", dims = 1:50, k.param = 20)
seurat_TNK <- FindClusters(seurat_TNK, resolution = 1.5)
seurat_TNK <- RunUMAP(seurat_TNK, dims = 1:50, reduction = "integrated.rpca", reduction.name = "umap")
DimPlot(seurat_TNK, group.by = "seurat_clusters", label = TRUE, split.by = "Group")

# integrated.rpca
seurat_TNK <- JoinLayers(seurat_TNK)
Tcell_markers <- FindAllMarkers(seurat_TNK, only.pos = TRUE, min.pct = 0.1)
write.csv(Tcell_markers, file = "Tcell_markers.csv")

prop2 <- prop.table(table(seurat_TNK$seurat_clusters, seurat_TNK$Group), margin = 2) %>% as.data.frame()
colnames(prop2) <- c("celltype", "patient", "proportion")
ggplot(prop2, aes(patient, proportion, fill = celltype)) +
  geom_bar(stat = "identity", position = "fill") +
  ggtitle("") +
  theme_bw() +
  theme(
    axis.ticks.length = unit(0.25, "cm"),
    axis.text = element_text(colour = "black"),
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, color = "black")
  ) +
  guides(fill = guide_legend(title = NULL))

Idents(seurat_TNK) <- "seurat_clusters"
Major.idents <- c(
  "T7_CD8_CXCR1_CTL","T2_CD4_LTB_TCM","NK3_FCGR3A","T6_CD8_GZMA_CTL","T1_CD4_LEF1_naive","T5_CD8_PDCD1_TEM",
  "T5_CD8_PDCD1_TEM","T4_CD8_CD69_TEM","NK2_XCL2","T4_CD8_CD69_TEM","T6_CD8_GZMA_CTL",
  "T3_CD8_LEF1_naive","T1_CD4_LEF1_naive","T5_CD8_PDCD1_TEM","T1_CD4_LEF1_naive","NK1_NCAM1"
)
names(Major.idents) <- levels(seurat_TNK)
seurat_TNK <- RenameIdents(seurat_TNK, Major.idents)

seurat_TNK@meta.data$celltype2 <- Idents(seurat_TNK)
seurat_TNK@meta.data$celltype2 <- factor(
  seurat_TNK@meta.data$celltype2,
  levels = c(
    "T1_CD4_LEF1_naive","T2_CD4_LTB_TCM","T3_CD8_LEF1_naive","T4_CD8_CD69_TEM","T5_CD8_PDCD1_TEM",
    "T6_CD8_GZMA_CTL","T7_CD8_CXCR1_CTL","NK1_NCAM1","NK2_XCL2","NK3_FCGR3A"
  )
)
Idents(seurat_TNK) <- "celltype2"
DimPlot(seurat_TNK)
saveRDS(seurat_TNK, file = "seurat_TNK.rds")

# 2) Marker dotplot + UMAP-----
Idents(seurat_TNK) <- "celltype2"
list_genes <- list(
  "1" = c("CD3D","CD3E","CD8A","CD4"),
  "T1_CD4_LEF1_naive" = c("CCR7","LEF1","IL6ST","MAL"),
  "T2_CD4_LTB_TCM" = c("LTB","IL7R","VIM","TIMP1","FTH1"),
  "T3_CD8_LEF1_naive" = c("NELL2","ACTN1"),
  "T4_CD8_CD69_TEM" = c("CEBPD","CD69","PHACTR2","PDCD4","CCL5"),
  "T5_CD8_PDCD1_TEM" = c("PDCD1","HLA-DQB1","SRSF7","CXCR4"),
  "T6_CD8_GZMA_CTL" = c("GZMA","NLRC5","P2RY8","PCSK7","XIST"),
  "T7_CD8_CXCR1_CTL" = c("CXCR1","CD52","CD3G","TGFBR3"),
  "NK1_NCAM1" = c("NCAM1","MKI67","MCM4","PCLAF"),
  "NK2_XCL2" = c("XCL2","CD160","KLRC2","KLRC3"),
  "NK3_FCGR3A" = c("FCGR3A","CLIC3","CD247","SPON2","MYOM2")
)

DotPlot(seurat_TNK, features = list_genes, cluster.idents = FALSE) +
  scale_color_gradient2(midpoint = 0, low = "darkgreen", mid = "gray95", high = "#A50026") +
  theme(
    panel.border = element_rect(color = "black"),
    panel.spacing = unit(1, "mm"),
    strip.text = element_blank(),
    strip.placement = "outside",
    axis.line = element_blank(),
    axis.text.x = element_text(angle = 90, hjust = 1)
  ) +
  labs(x = "", y = "")
ggsave("dotplot.pdf", width = 14, height = 5, dpi = 300)

# 3) function_genes---
T_markers_Exp <- AverageExpression(seurat_TNK, features = unlist(T_fun_Markers))$RNA
annotaion_gene <- data.frame(geneType = rep(names(T_fun_Markers), times = sapply(T_fun_Markers, length)))
rownames(annotaion_gene) <- unlist(T_fun_Markers)
geneType_cols <- list(geneType = c(
  "Naive" = "#a2c5a5",
  "Resident" = "#77a1ec",
  "Inhibitory" = "#edb889",
  "Cytokines" = "#e3edc0",
  "Co_stimulatory" = "#cd8ab2",
  "TF" = "#86c2d7",
  "Treg" = "#f0bed7"
))

pdf("./fig/heatmapT.pdf", width = 9, height = 3)
pheatmap::pheatmap(
  t(T_markers_Exp[setdiff(unlist(T_fun_Markers), c("IL2","IL17A","IL17F")), ]),
  color = rev(colorRampPalette(RColorBrewer::brewer.pal(10, "RdBu"))(60)),
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  scale = "column",
  show_colnames = TRUE,
  show_rownames = TRUE,
  cellwidth = 10,
  cellheight = 10,
  border_color = "white",
  annotation_col = annotaion_gene,
  annotation_colors = geneType_cols
)
dev.off()

# 4) Rmagic----
reticulate::conda_list()
use_condaenv("python36", required = TRUE)
use_python(python = "~/miniconda3/envs/python36/bin/python", required = TRUE)
pymagic_is_available()

seurat_TNK <- readRDS("seurat_TNK.rds")
seurat_TNK[["RNA"]] <- as(object = seurat_TNK[["RNA"]], Class = "Assay")
seurat_TNK <- magic(data = seurat_TNK, assay = "RNA", solver = "approximate", n_pca = 50, n_jobs = 4, genes = "IFNG")
saveRDS(seurat_TNK, file = "seurat_TNK_magic.rds")

features <- c("PDCD1","MTX1","TGFB1","IFNG","LAG3")
VlnPlot(
  seurat_TNK, features = features,
  group.by = "celltype2", pt.size = 0,
  split.by = "Group", split.plot = TRUE, log = TRUE, ncol = 5
) &
  theme(
    axis.title.x = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.y = element_text(color = "black"),
    axis.ticks.y = element_blank(),
    axis.title.y = element_text(color = "black", size = 15),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "black", size = 1.2, linetype = "solid"),
    panel.spacing = unit(0.12, "cm"),
    plot.title = element_text(hjust = 0.5),
    legend.position = "none"
  ) & theme_bw() &
  stat_compare_means(
    method = "wilcox.test", hide.ns = FALSE,
    comparisons = my_comparisons,
    label = "p.format", bracket.size = 0.8,
    tip.length = 0, size = 6
  ) &
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.1))) &
  labs(x = "", y = "") &
  scale_fill_manual(values = c("#3498DB", "#c95863"))
ggsave("RmagicT2.pdf", width = 10, height = 2)

# 5) GSEA------
cd4_table <- read.csv("Tcell_fgsea_celltype.csv")
t_cell_related <- c(
  "HALLMARK_INTERFERON_GAMMA_RESPONSE",
  "KEGG_ANTIGEN_PROCESSING_AND_PRESENTATION",
  "REACTOME_MHC_CLASS_II_ANTIGEN_PRESENTATION",
  "REACTOME_INTERFERON_GAMMA_SIGNALING",
  "GOBP_CELLULAR_RESPONSE_TO_TYPE_II_INTERFERON",
  "GOBP_RESPONSE_TO_TUMOR_NECROSIS_FACTOR",
  "GOBP_MONOCYTE_CHEMOTAXIS",
  "GOBP_POSITIVE_REGULATION_OF_ERK1_AND_ERK2_CASCADE",
  "GOBP_MONOCYTE_CHEMOTAXIS"
)

T.order <- c(
  "T1_CD4_LEF1_naive","T2_CD4_LTB_TCM","T3_CD8_LEF1_naive","T4_CD8_CD69_TEM","T5_CD8_PDCD1_TEM",
  "T6_CD8_GZMA_CTL","T7_CD8_CXCR1_CTL","NK1_NCAM1","NK2_XCL2","NK3_FCGR3A"
)
T.cols <- c(
  "#4682B4","#87CEEB","#6495ED","#B3E5FC","#FF6B6B",
  "#F8BBD0","#E1BEE7","#B39DDB","#CE93D8","#9FA8DA"
)

fgsea <- filter(cd4_table, pathway %in% t_cell_related) %>%
  mutate(
    group = ifelse(NES > 0, "up", "down"),
    pathway = factor(pathway, levels = unique(t_cell_related)),
    celltype = factor(celltype, levels = T.order)
  )

ggplot(fgsea, aes(x = group, y = pathway, color = NES)) +
  geom_point(aes(size = -log10(pval), colour = NES)) +
  ggtitle("celltype") +
  facet_grid2(
    ~celltype, scales = "free_y", space = "free_y", drop = FALSE,
    strip = strip_themed(
      background_x = elem_list_rect(fill = T.cols),
      text_x = elem_list_text(angle = 270)
    )
  ) +
  theme_bw() +
  scale_color_gradient2(low = "#77C034", mid = "white", high = "#C388FE", midpoint = 0) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1), axis.title = element_blank())
ggsave("gsea_T.pdf", width = 10, height = 5)

# 6) kernel----
plot_data_sub <- FetchData(seurat_TNK, vars = c("umapunintegrated_1","umapunintegrated_2","celltype2","Group")) %>%
  mutate(
    umapscaled_1 = scales::rescale(umapunintegrated_1),
    umapscaled_2 = scales::rescale(umapunintegrated_2)
  )

kernel_tbl <- kde2d_contrast(
  data_tbl = plot_data_sub,
  x = umapunintegrated_1, y = umapunintegrated_2, kernel_group = Group,
  kernel_subsets_a = c("TP53_mut"), kernel_subsets_b = c("TP53_wt")
) %>% filter(value.x > 0.001 & value.y > 0.001)

rdbu <- rev(RColorBrewer::brewer.pal(7, "RdBu"))

plot_data_label <- plot_data_sub %>%
  group_by(celltype2) %>%
  summarise(
    UMAP_1 = median(umapunintegrated_1),
    UMAP_2 = median(umapunintegrated_2),
    umapscaled_1 = median(umapscaled_1),
    umapscaled_2 = median(umapscaled_2)
  )

ggplot() +
  ggrastr::geom_point_rast(
    aes(umapscaled_1, umapscaled_2),
    color = "grey80", size = 0.01, alpha = 0.02,
    data = plot_data_sub, raster.dpi = 50
  ) +
  ggrastr::geom_point_rast(
    aes(x, y, color = value_quenched),
    data = kernel_tbl, size = 0.01, raster.dpi = 50
  ) +
  geom_point(aes(umapscaled_1, umapscaled_2), color = "white", data = plot_data_label, alpha = 0.5, size = 6) +
  geom_text(aes(umapscaled_1, umapscaled_2, label = celltype2), color = "black", data = plot_data_label) +
  scale_color_gradientn(
    colours = rdbu,
    values = scales::rescale(c(min(kernel_tbl$value_quenched), 0, max(kernel_tbl$value_quenched)))
  ) +
  guides(
    color = guide_colorbar(
      label.position = "right",
      title.position = "top",
      title.hjust = 0,
      title.vjust = 1,
      direction = "vertical"
    )
  ) +
  theme_void() +
  theme(
    aspect.ratio = 1,
    legend.key.height = unit(0.05, "npc"),
    legend.key.width = unit(0.03, "npc"),
    legend.position = c(1.2, 1),
    legend.justification = c("right", "top"),
    plot.title = element_text(hjust = 0.5, vjust = 0.5, face = "plain", size = 18)
  ) +
  labs(color = "i")
ggsave("kernel_umap_TNK.pdf", width = 6, height = 4)

# 7) wilcox----
metadata <- seurat_TNK@meta.data
metadata$cell <- rownames(metadata)
plot_data <- metadata[, c("orig.ident","cell","celltype2","Group")]

plot_data_summary <- plot_data %>%
  group_by(orig.ident, celltype2, Group) %>%
  summarise(n_cells = n(), .groups = "drop") %>%
  group_by(orig.ident) %>%
  mutate(total_cells = sum(n_cells), prop = n_cells / total_cells) %>%
  ungroup()

color_df <- data.frame(
  orig.ident = names(col_sam),
  color = unname(col_sam),
  stringsAsFactors = FALSE
)
plot_data_summary <- merge(plot_data_summary, color_df, by = "orig.ident", all.x = TRUE)
plot_data_summary$Group <- factor(plot_data_summary$Group, levels = c("TP53_wt","TP53_mut"))

p <- ggplot(plot_data_summary, aes(x = Group, y = prop)) +
  geom_boxplot(fill = "white", alpha = 1, outlier.shape = NA, color = "black", size = 0.7) +
  geom_point(aes(color = color), size = 2, position = position_jitter(width = 0.1)) +
  scale_y_continuous(labels = scales::percent) +
  scale_fill_manual(values = c("TP53_wt" = "#B3CDE3", "TP53_mut" = "#F4C0C0")) +
  scale_color_identity() +
  stat_compare_means(
    method = "wilcox.test",
    comparisons = list(c("TP53_wt","TP53_mut")),
    label = "p.format", hide.ns = FALSE,
    vjust = 1.5, step.increase = 0.01,
    bracket.size = 0.5, tip.length = 0
  ) +
  labs(x = NULL, y = NULL, title = NULL) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.background = element_rect(fill = tnk_colors),
    legend.position = "none"
  )

ridiculous_strips <- strip_themed(
  background_x = elem_list_rect(fill = c(
    "#4682B4","#87CEEB","#6495ED","#B3E5FC","#FF6B6B",
    "#F8BBD0","#E1BEE7","#B39DDB","#CE93D8","#9FA8DA"
  )),
  text_x = elem_list_text(colour = c("white","white"), face = c("bold","bold"))
)

p1 <- p + facet_wrap2(~celltype2, ncol = 5, scales = "free_y", strip = ridiculous_strips)
ggsave("compareT1.pdf", width = 7.5, height = 3.5)

# 8) glm----
meta_bm <- seurat_TNK@meta.data %>%
  select(orig.ident, Group, celltype_merged) %>%
  filter(!is.na(orig.ident), !is.na(Group), !is.na(celltype_merged)) %>%
  mutate(
    Group = factor(Group, levels = c("TP53_wt","TP53_mut")),
    celltype_merged = factor(celltype_merged, levels = intersect(names(cols_aml), unique(celltype_merged)))
  )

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
  do({
    fit <- glm(cbind(n_in, n_out) ~ Group, family = binomial, data = .)
    co <- summary(fit)$coefficients
    logOR <- unname(coef(fit)["GroupTP53_mut"])
    se <- co["GroupTP53_mut","Std. Error"]
    tibble(pval = co["GroupTP53_mut","Pr(>|z|)"], logOR = logOR, se = se)
  }) %>%
  ungroup() %>%
  mutate(
    log2FC = logOR / log(2), se_log2 = se / log(2),
    padj = p.adjust(pval, "BH"),
    CI_low = log2FC - 1.96 * se_log2, CI_high = log2FC + 1.96 * se_log2,
    sig = case_when(padj <= 0.001 ~ "***", padj <= 0.01 ~ "**", padj <= 0.05 ~ "*", TRUE ~ "")
  )

if (!exists("col_sam")) col_sam <- setNames(rep("grey30", length(unique(mod_bm$orig.ident))), unique(mod_bm$orig.ident))

p_glm <- ggplot(stats_glm, aes(x = celltype_merged, y = log2FC, fill = log2FC > 0)) +
  geom_col(width = 0.7, show.legend = FALSE) +
  geom_errorbar(aes(ymin = CI_low, ymax = CI_high), width = 0.2, colour = "black", linewidth = 0.6) +
  geom_hline(yintercept = 0, color = "grey60") +
  geom_text(aes(label = sig), vjust = -0.6, size = 5) +
  scale_fill_manual(values = c(`TRUE` = "#CD5C5C", `FALSE` = "#4682B4")) +
  labs(
    x = "Tcell subtype",
    y = "log2 Odds Ratio (TP53_mut / TP53_wt)",
    title = "Tcell composition differences (celltype_merged)"
  ) +
  theme_classic(base_size = 14) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  expand_limits(y = max(stats_glm$CI_high, na.rm = TRUE) + 0.5)

ggsave("Tcell_glm_bar_celltype_merged.pdf", plot = p_glm, width = 7, height = 4)

# 9) score----
cytotoxic_genes <- c("PRF1","IFNG","GNLY","NKG7","GZMB","GZMA","GZMH","KLRK1","KLRB1","KLRD1","CTSW","CST7","CCL4","CCL3")
exhausted_genes <- c("PDCD1","CTLA4","LAG3","HAVCR2","CD244","CD160","TIGIT")

gene_modules <- list(
  Cytotoxic = cytotoxic_genes,
  Exhausted = exhausted_genes
)

seurat_TNK <- AddModuleScore(seurat_TNK, features = gene_modules, name = names(gene_modules))

meta <- seurat_TNK@meta.data
scores_df <- meta[, c("celltype2","Cytotoxic1","Exhausted2")]
data <- scores_df %>%
  group_by(celltype2) %>%
  summarise(
    Cytotoxic = mean(Cytotoxic1, na.rm = TRUE),
    Exhausted = mean(Exhausted2, na.rm = TRUE),
    .groups = "drop"
  ) %>% as.data.frame()

colnames(data) <- c("celltype","Cytotoxic","Exhausted")

ggplot(data, aes(x = Cytotoxic, y = Exhausted)) +
  geom_point(aes(color = celltype), size = 6, alpha = 0.8) +
  geom_text(aes(label = celltype), hjust = -0.1, vjust = 0.5, size = 3.5) +
  scale_color_manual(values = c(
    "T1_CD4_LEF1_naive" = "#4682B4",
    "T2_CD4_LTB_TCM"    = "#87CEEB",
    "T3_CD8_LEF1_naive" = "#6495ED",
    "T4_CD8_CD69_TEM"   = "#B3E5FC",
    "T5_CD8_PDCD1_TEM"  = "#FF6B6B",
    "T6_CD8_GZMA_CTL"   = "#F8BBD0",
    "T7_CD8_CXCR1_CTL"  = "#E1BEE7",
    "NK1_NCAM1"         = "#B39DDB",
    "NK2_XCL2"          = "#CE93D8",
    "NK3_FCGR3A"        = "#9FA8DA"
  )) +
  scale_x_continuous(breaks = seq(-0.9, 1.2, by = 0.4)) +
  scale_y_continuous(breaks = seq(-0.09, 0.15, by = 0.02)) +
  theme_minimal() +
  theme(
    legend.position = "none",
    panel.grid.major = element_line(color = "grey90"),
    panel.border = element_rect(color = "black", fill = NA, size = 1.2),
    panel.grid.minor = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.title = element_text(size = 12)
  ) +
  expand_limits(x = c(-0.9, 1.4), y = c(-0.09, 0.13))

ggsave("Tscro.pdf", width = 6.5, height = 4.5)

# 10) monocle3----
data1 <- LayerData(seurat_TNK, assay = "RNA", layer = "counts")
cell_metadata <- seurat_TNK@meta.data
gene_annotation <- data.frame(gene_short_name = rownames(data1))
rownames(gene_annotation) <- rownames(data1)

cds <- new_cell_data_set(data1, cell_metadata = cell_metadata, gene_metadata = gene_annotation)
cds@int_colData$reducedDims$UMAP <- Embeddings(seurat_TNK, reduction = "umap.unintegrated")

cds <- cluster_cells(cds, reduction_method = "UMAP")
cds <- learn_graph(
  cds, use_partition = FALSE,
  learn_graph_control = list(minimal_branch_len = 20, euclidean_distance_ratio = 10)
)

plot_cells(cds, color_cells_by = "celltype2")
DimPlot(
  seurat_TNK, raster = TRUE, label = TRUE, label.box = TRUE, label.color = "white",
  reduction = "umap.unintegrated", group.by = "celltype2", pt.size = 2, cols = tnk_colors,
  repel = TRUE
)

cds <- order_cells(cds)

seurat <- AddMetaData(
  seurat_TNK,
  metadata = pseudotime(cds, reduction_method = "UMAP"),
  col.name = "pt_monocle3"
)

plot_cells(
  cds,
  color_cells_by = "pseudotime",
  group_cells_by = "cluster",
  label_cell_groups = FALSE,
  label_leaves = FALSE,
  label_branch_points = FALSE,
  show_trajectory_graph = FALSE,
  rasterize = FALSE,
  graph_label_size = 1.5
) +
  ggtitle("monocle3") +
  theme(panel.border = element_rect(fill = NA, color = "black", size = 1, linetype = "solid"),
        legend.position = "bottom")

ggsave("./monocle2.pdf", width = 3, height = 3)

plot_cells(
  cds,
  label_cell_groups = FALSE,
  color_cells_by = "pseudotime",
  label_branch_points = FALSE,
  label_roots = FALSE,
  label_leaves = FALSE,
  graph_label_size = 0,
  cell_size = 2,
  trajectory_graph_color = "black",
  trajectory_graph_segment_size = 2
)
ggsave("./monocle1.pdf", width = 4.5, height = 3)

pseudotime_df <- pseudotime(cds) %>%
  as.data.frame() %>%
  tibble::rownames_to_column(var = "cell")
colnames(pseudotime_df) <- c("cell","peu")

meta <- seurat_TNK@meta.data
meta$cell <- rownames(meta)

merge_data <- pseudotime_df %>% inner_join(meta, by = "cell") %>% arrange(peu)
merge_data$Group <- factor(merge_data$Group, levels = c("TP53_wt","TP53_mut"))

data <- merge_data[!merge_data$celltype2 %in% c("NK1_NCAM1","NK2_XCL2","NK3_FCGR3A"), ]
data$celltype2 <- droplevels(data$celltype2)

ggplot(data, aes(peu, fill = celltype2, color = celltype2)) +
  geom_density(alpha = 0.5, size = 1.2) +
  scale_fill_manual(values = T.cols) +
  scale_color_manual(values = T.cols) +
  theme_minimal() +
  scale_y_continuous(expand = c(0, 0)) +
  scale_x_continuous(expand = c(0, 0)) +
  theme(axis.line = element_blank(),
        axis.ticks.y = element_blank(),
        axis.text.y = element_blank(),
        axis.text.x = element_blank()) +
  facet_wrap(~Group) +
  labs(title = "", x = "Pseudotime", y = "Density") +
  NoLegend() +
  geom_hline(yintercept = 0, color = "black") +
  geom_hline(yintercept = 0.45, color = "black") +
  geom_hline(yintercept = 0.25, color = "red", linetype = "dashed") +
  geom_vline(xintercept = 0, color = "black") +
  geom_vline(xintercept = 20.5, color = "black")

# 11) liana-------
Idents(seurat) <- "orig.ident"
seurat <- subset(seurat, downsample = 1000)

exp <- magic(LayerData(seurat, layer = "counts"))
seurat@assays[["MAGIC"]] <- CreateAssay5Object(data = exp$result)
seurat@assays[["MAGIC"]]@key <- "magic_"

seurat <- subset(seurat)
seurat <- NormalizeData(seurat) %>% FindVariableFeatures() %>% ScaleData() %>% RunPCA()

pct <- seurat[["pca"]]@stdev / sum(seurat[["pca"]]@stdev) * 100
cumu <- cumsum(pct)
pc.use <- min(which(cumu > 90 & pct < 5)[1],
              sort(which((pct[1:(length(pct)-1)] - pct[2:length(pct)]) > 0.1), decreasing = TRUE)[1] + 1)
rm(pct, cumu)

options(future.globals.maxSize = 100000 * 1024^6)

seurat <- RunUMAP(seurat, reduction = "pca", reduction.name = "umap", dims = 1:pc.use)

FeaturePlot(seurat, features = c("PDCD1","HAVCR2","CTLA4","CD274")) +
  DimPlot(seurat, group.by = "cell_type2")

seurat <- subset(seurat, celltype %in% c("NK1_NCAM1","NK2_XCL2","NK3_FCGR3A"), invert = TRUE)

Idents(seurat) <- "orig.ident"
seurat <- subset(seurat, downsample = 1000)

liana_list <- list()
for (r in show_resources()) {
  liana_list[[r]] <- liana_wrap(
    seurat, min_cells = 0, idents_col = "celltype", base = NaN,
    assay = "RNA", workers = 1, method = show_methods(), resource = r
  ) %>% liana_aggregate() %>% mutate(resource = r)
}

liana <- liana %>% liana_aggregate()
dplyr::glimpse(liana)
write.csv(liana, "liana_result.csv")

seurat@assays$MAGIC$counts <- seurat@assays$MAGIC$data
DefaultAssay(seurat) <- "MAGIC"

seurat$celltype <- ifelse(
  seurat$cell_type2 == "AML",
  ifelse(seurat$Group == "TP53_mut", "AML_TP53_mut", "AML_TP53_wt"),
  seurat$cell_type2
)

Idents(seurat) <- "celltype"

liana <- liana_wrap(
  seurat, min_cells = 0, idents_col = "celltype", base = NaN,
  assay = "MAGIC", workers = 1
) %>% liana_aggregate()

write.csv(liana, "liana_result_after_magic.csv")

liana_dotplot(
  liana %>% filter(ligand.complex %in% c("PDCD1LG2","CD274") & receptor.complex %in% c("PDCD2","PDCD1")),
  source_groups = c("AML_TP53_mut","AML_TP53_wt"),
  target_groups = c("Plasma","Neutrophil","DC","Macrophage","NK","CD8_T","Monocyte","B_cell","CD4_T"),
  size.label = "-log10(Pvalue + 1e-10)",
  invert_specificity = TRUE, specificity = "cellphonedb.pvalue"
) +
  theme(axis.text.x = element_text(angle = 50, hjust = 1)) +
  scale_color_gradientn(colours = viridis::viridis(20), limits = c(0, 0.02), oob = scales::squish)

ggsave("main_PDCD1.pdf", width = 12, height = 6)
