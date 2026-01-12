suppressPackageStartupMessages({
  library(Seurat)
  library(tidyverse)
  library(clustree)
  library(monocle3)
  library(patchwork)
  library(ggrastr)
  library(RColorBrewer)
  library(ComplexHeatmap)
  library(circlize)
  library(viridis)
  library(ggpubr)
  library(ggh4x)
  library(ggridges)
})

save_pdf <- function(file, width = 7, height = 5, expr) {
  pdf(file, width = width, height = height, onefile = TRUE)
  on.exit(dev.off(), add = TRUE)
  force(expr)
}

# 1) AML subset + clustering
seurat_aml <- subset(seurat_all, subset = CellType_RF == "Leukemia")

seurat_aml <- ScaleData(seurat_aml)
seurat_aml <- RunPCA(seurat_aml)
reduc_use <- if ("integrated.dr" %in% Reductions(seurat_aml)) "integrated.dr" else "pca"

seurat_aml <- RunUMAP(seurat_aml, dims = 1:30, reduction = reduc_use)
seurat_aml <- FindNeighbors(seurat_aml, dims = 1:30, reduction = reduc_use)

resolutions <- c(0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,1.0,1.1,1.2,1.3,1.4,1.6,1.8,2.0)
seurat_aml <- FindClusters(seurat_aml, resolution = resolutions)

clustree(seurat_aml, prefix = "RNA_snn_res.")
sapply(resolutions, \(r) length(unique(seurat_aml@meta.data[[paste0("RNA_snn_res.", r)]])))

seurat_aml <- FindClusters(seurat_aml, resolution = 0.6)


# 2) Marker dotplot + UMAP + proportions
gene_panels <- list(
  "C1-LSPC-GATA2" = c("GATA2","CD96","CD38"),
  "C2-LSPC-CD34"  = c("CD34","HOPX"),
  "C3-LSPC-MCM4"  = c("MCM4","HELLS"),
  "C4-LSPC-MKI67" = c("MKI67","CENPF","CDC20"),
  "C5-LSPC-RUNX3" = c("RUNX3","CXCR4","MKNK2"),
  "C6-GMP-like"   = c("AZU1","ELANE","MPO"),
  "C7-Mono-CD14"  = c("CD14","NCF2","NCF1"),
  "C8-Mono-S100P" = c("S100P","S100A8","S100A9"),
  "C9-Mono-FCGR3A"= c("FCGR3A","CD68","CSF1R"),
  "C10-DC-like"   = c("HLA-DRA","CD1C","HLA-DQB1")
)

cell_types <- names(gene_panels)
seurat_aml$celltype_merged <- factor(seurat_aml$celltype_merged, levels = cell_types)

cols_aml <- c(
  "C1-LSPC-GATA2"="#89c3eb","C2-LSPC-CD34"="#3eb370","C3-LSPC-MCM4"="#88cb7f","C4-LSPC-MKI67"="#c1d8ac",
  "C5-LSPC-RUNX3"="#c3d825","C6-GMP-like"="#e83929","C7-Mono-CD14"="#ec6d71","C8-Mono-S100P"="#FFC5BF",
  "C9-Mono-FCGR3A"="#f4b3c2","C10-DC-like"="#FFD580"
)

p_dot <- DotPlot(seurat_aml, features = gene_panels, group.by = "celltype_merged", dot.scale = 5) +
  scale_color_gradient2(midpoint = 0, low = "darkgreen", mid = "gray95", high = "#A50026") +
  theme(
    panel.border = element_rect(color = "black"),
    panel.spacing = unit(1, "mm"),
    strip.text = element_blank(),
    strip.placement = "outside",
    axis.line = element_blank(),
    axis.text.x = element_text(angle = 90, hjust = 1)
  ) + labs(x = NULL, y = NULL)
ggsave("Dotplot_aml_genes.pdf", plot = p_dot, width = 10, height = 4)

p_umap <- DimPlot(seurat_aml, group.by = "celltype_merged", cols = cols_aml, reduction = "umap",
                  raster = TRUE, pt.size = 2) +
  labs(title = "Leukemia", color = "Cell Types", x = "UMAP 1", y = "UMAP 2") +
  theme_minimal(base_size = 10) +
  theme(plot.title = element_text(size = 18, hjust = 0.5),
        legend.title = element_text(size = 20, face = "plain"),
        legend.text = element_text(size = 20, face = "plain"),
        strip.text = element_text(size = 22, face = "plain"),
        panel.grid = element_blank())
ggsave("Umap_AML_celltype.pdf", plot = p_umap, width = 7.5, height = 5)

p_umap_split <- DimPlot(seurat_aml, group.by = "celltype_merged", cols = cols_aml, reduction = "umap",
                        split.by = "Group", raster = TRUE, pt.size = 2) +
  labs(title = "Leukemia", color = "Cell Types", x = "UMAP 1", y = "UMAP 2") +
  theme_minimal(base_size = 10) +
  theme(plot.title = element_text(size = 18, hjust = 0.5),
        legend.title = element_text(size = 20, face = "plain"),
        legend.text = element_text(size = 20, face = "plain"),
        strip.text = element_text(size = 22, face = "plain"),
        panel.grid = element_blank())
ggsave("Umap_AML_celltype_split.pdf", plot = p_umap_split, width = 10, height = 5)

percentage_data <- seurat_aml@meta.data %>%
  count(Group, predicted_celltype = celltype_merged, name = "n") %>%
  group_by(Group) %>%
  mutate(percentage = n / sum(n) * 100) %>%
  ungroup() %>%
  mutate(Group = factor(Group, levels = c("TP53_wt","TP53_mut")))

p_prop <- ggplot(percentage_data, aes(x = Group, y = percentage, fill = predicted_celltype)) +
  geom_col() +
  scale_fill_manual(values = cols_aml) +
  labs(x = "Group", y = "Percentage of Cells (%)") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        plot.title = element_text(hjust = 0.5))
ggsave("Prop_AML_celltype.pdf", plot = p_prop, width = 4, height = 5)


# 3) Monocle3 pseudotime on Seurat UMAP
md <- seurat_aml@meta.data
lspc <- c("C1-LSPC-GATA2","C2-LSPC-CD34","C3-LSPC-MCM4","C4-LSPC-MKI67","C5-LSPC-RUNX3")
mono <- c("C7-Mono-CD14","C8-Mono-S100P","C9-Mono-FCGR3A")
gmp  <- "C6-GMP-like"
dc   <- "C10-DC-like"

md$celltype_new <- case_when(
  md$celltype_merged %in% lspc ~ "LSPC",
  md$celltype_merged %in% mono ~ "Monocyte-like",
  md$celltype_merged %in% gmp  ~ "GMP-like",
  md$celltype_merged %in% dc   ~ "DC-like",
  TRUE ~ as.character(md$celltype_merged)
)
seurat_aml@meta.data <- md

if ("JoinLayers" %in% getNamespaceExports("Seurat")) seurat_aml <- JoinLayers(seurat_aml)
cnt <- GetAssayData(seurat_aml, assay = "RNA", layer = "counts")
gene_anno <- data.frame(gene_short_name = rownames(cnt), row.names = rownames(cnt))
cds <- new_cell_data_set(cnt, cell_metadata = seurat_aml@meta.data, gene_metadata = gene_anno)

cds <- preprocess_cds(cds, num_dim = 30)
cds <- reduce_dimension(cds, preprocess_method = "PCA")

umap_embed <- Embeddings(seurat_aml, reduction = "umap")
umap_embed <- umap_embed[colnames(cds), , drop = FALSE]
reducedDims(cds)$UMAP <- umap_embed

cds <- cluster_cells(cds)
cds <- learn_graph(cds, use_partition = FALSE)
cds <- order_cells(cds)

p_mono_ct <- plot_cells(cds, color_cells_by = "celltype_merged",
                        label_groups_by_cluster = FALSE, label_leaves = FALSE, label_branch_points = FALSE,
                        cell_size = 0.4) + scale_color_manual(values = cols_aml)
p_mono_ct <- ggrastr::rasterise(p_mono_ct, layer = "Point", dpi = 300)
ggsave("monocle_celltype_umap.pdf", plot = p_mono_ct, width = 6, height = 5.2)

p_mono_pt <- plot_cells(cds, color_cells_by = "pseudotime",
                        label_cell_groups = FALSE, label_leaves = FALSE, label_branch_points = FALSE,
                        show_trajectory_graph = FALSE, cell_size = 0.3)
p_mono_pt <- ggrastr::rasterise(p_mono_pt, layer = "Point", dpi = 300)
ggsave("monocle_pseudotime_umap.pdf", plot = p_mono_pt, width = 6, height = 5.2)

p_mono_pt_g <- plot_cells(cds, color_cells_by = "pseudotime",
                          label_cell_groups = FALSE, label_leaves = FALSE, label_branch_points = FALSE,
                          show_trajectory_graph = TRUE, cell_size = 0.4) +
  scale_colour_gradientn(colours = colorRampPalette(rev(brewer.pal(10, "RdYlBu")))(100))
p_mono_pt_g <- ggrastr::rasterise(p_mono_pt_g, layer = "Point", dpi = 300)
ggsave("monocle_pseudotime_graph_umap.pdf", plot = p_mono_pt_g, width = 6, height = 5.2)

save(cds, file = "cds_umap_monocle3.RData")

pt <- monocle3::pseudotime(cds)
meta_cds <- as.data.frame(colData(cds))

plot_data <- tibble(
  cell_id = names(pt),
  pseudotime = unname(pt),
  cell_type = meta_cds[names(pt), "celltype_new", drop = TRUE],
  status = meta_cds[names(pt), "Group", drop = TRUE]
) %>%
  filter(is.finite(pseudotime)) %>%
  mutate(status = factor(status, levels = c("TP53_wt","TP53_mut")),
         cell_type = factor(cell_type, levels = c("LSPC","GMP-like","Monocyte-like","DC-like")))

col_ct4 <- c("LSPC"="#a8c97f","GMP-like"="#f09199","Monocyte-like"="#f8b862","DC-like"="#f5e56b")

p_ridge_ct <- ggplot(plot_data, aes(x = pseudotime, y = cell_type, fill = cell_type)) +
  geom_density_ridges(scale = 4, alpha = 0.7) +
  scale_fill_manual(values = col_ct4) +
  theme_ridges() + labs(title = "Cell Type Density Along Pseudotime", x = "Pseudotime", y = "Cell Type") +
  theme(legend.position = "none")
ggsave("density_plot_celltype_all.pdf", plot = p_ridge_ct, width = 8, height = 4.5)

p_ridge_ct_facet <- p_ridge_ct + facet_wrap(~ status, ncol = 2)
ggsave("density_plot_celltype_by_group.pdf", plot = p_ridge_ct_facet, width = 12, height = 6)

p_ridge_group <- ggplot(plot_data, aes(x = pseudotime, y = status, fill = status)) +
  geom_density_ridges(alpha = 0.7, scale = 1.5, rel_min_height = 0.01) +
  scale_fill_manual(values = c("TP53_wt"="#89c3eb","TP53_mut"="#ee827c")) +
  theme_ridges() +
  labs(title = "Pseudotime Distribution by TP53 Status", x = "Pseudotime", y = NULL) +
  theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
        axis.title = element_text(size = 12),
        axis.text = element_text(size = 10),
        legend.position = "none")
ggsave("ridge_pseudotime_by_group.pdf", plot = p_ridge_group, width = 7, height = 3.5)


# 4) Pseudotime heatmaps
genes1 <- c("CDK6","SPINK2","GATA2","CD99","SOX4","CD34","HOPX","FCGR3A","S100A8","S100A9","LYZ","CD14","CD68","CD1C",
            "MYBL2","S100P","IL17RA","CEBPB","MPO","ELANE","PRTN3","CTSG","AZU1","RNASE2","MS4A3","NDRG1",
            "HMOX1","ALOX5","SAT1","MCL1","IFI30","BCL2A1")
genes1 <- intersect(genes1, rownames(rowData(cds)))

expr_mat <- monocle3::exprs(cds)[genes1, order(pt), drop = FALSE]
cells_ord <- colnames(expr_mat)

smooth_z <- function(mat) {
  m <- t(apply(mat, 1, \(x) smooth.spline(x, df = 3)$y))
  m <- t(apply(m, 1, \(x) {s <- sd(x); if (is.finite(s) && s > 0) (x - mean(x)) / s else rep(0, length(x))}))
  rownames(m) <- rownames(mat); colnames(m) <- colnames(mat)
  m
}

pt_z <- smooth_z(expr_mat)
cellInfo <- seurat_aml@meta.data[cells_ord, "celltype_new", drop = FALSE]
ann_ct <- HeatmapAnnotation(celltype = cellInfo$celltype_new, col = list(celltype = col_ct4))

gene_peak <- apply(pt_z, 1, which.max)

save_pdf("heatmap_pseudotime_celltype.pdf", width = 10, height = 6, {
  Heatmap(
    pt_z, row_km = 3, name = "z-score", col = viridis(256),
    show_row_names = TRUE, show_column_names = FALSE,
    row_names_gp = gpar(fontsize = 6),
    cluster_rows = FALSE, cluster_row_slices = FALSE, cluster_columns = FALSE,
    top_annotation = ann_ct, row_order = order(gene_peak),
    use_raster = TRUE
  )
})

genes2 <- c("CDK6","SPINK2","GATA2","CD99","SOX4","CD34","HOPX","FCGR3A","S100A8","S100A9","LYZ","CD14","CD68","CD1C",
            "MYBL2","S100P","IL17RA","CEBPB","AZU1","ELANE","MPO","SLC40A1","HMOX1","ALOX5","SAT1","MCL1","IFI30","BCL2A1","RHOA")
genes2 <- intersect(genes2, rownames(rowData(cds)))

expr2 <- monocle3::exprs(cds)[genes2, order(pt), drop = FALSE]
cells2 <- colnames(expr2)
group_info <- seurat_aml@meta.data[cells2, "Group"]

mat_wt  <- expr2[, group_info == "TP53_wt", drop = FALSE]
mat_mut <- expr2[, group_info == "TP53_mut", drop = FALSE]
z_wt  <- smooth_z(mat_wt)
z_mut <- smooth_z(mat_mut)
z_comb <- cbind(z_wt, z_mut)

ann_group <- HeatmapAnnotation(
  Group = factor(c(rep("TP53_wt", ncol(z_wt)), rep("TP53_mut", ncol(z_mut)))),
  col = list(Group = c("TP53_wt"="#38a1db","TP53_mut"="#d7003a"))
)

save_pdf("heatmap_pseudotime_group_split.pdf", width = 10, height = 6, {
  Heatmap(
    z_comb, name = "z-score", col = viridis(256),
    show_row_names = TRUE, show_column_names = FALSE,
    row_names_gp = gpar(fontsize = 6),
    top_annotation = ann_group,
    row_order = genes2, cluster_rows = FALSE, cluster_columns = FALSE,
    column_split = factor(c(rep("TP53_wt", ncol(z_wt)), rep("TP53_mut", ncol(z_mut)))),
    column_title = "Group: %s", column_title_gp = gpar(fontsize = 10, fontface = "bold"),
    use_raster = TRUE
  )
})


# 5) Composition statistics (Wilcox + binomial GLM)
meta_bm <- seurat_aml@meta.data %>%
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

p_wilcox <- ggplot(mod_bm, aes(x = Group, y = prop_in)) +
  geom_boxplot(alpha = 0.3, outlier.shape = NA, aes(fill = Group)) +
  geom_jitter(aes(color = orig.ident), width = 0.2, size = 1.5, alpha = 0.9) +
  scale_color_manual(values = col_sam) +
  facet_wrap2(~ celltype_merged, scales = "free_y", ncol = 5, drop = FALSE,
              strip = strip_themed(background_x = elem_list_rect(fill = cols_aml[celltypes]))) +
  stat_compare_means(method = "wilcox.test", label = "p.format",
                     comparisons = list(c("TP53_wt","TP53_mut")),
                     p.adjust.method = "BH", label.y.npc = "top") +
  scale_fill_manual(values = c("TP53_wt"="#4682B4","TP53_mut"="#CD5C5C")) +
  labs(y = "Proportion (within AML per sample)", x = NULL) +
  theme_bw() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave("AML_prop_wilcox_celltype_merged.pdf", plot = p_wilcox, width = 10, height = 5)

p_glm <- ggplot(stats_glm, aes(x = celltype_merged, y = log2FC, fill = log2FC > 0)) +
  geom_col(width = 0.7, show.legend = FALSE) +
  geom_errorbar(aes(ymin = CI_low, ymax = CI_high), width = 0.2, colour = "black", linewidth = 0.6) +
  geom_hline(yintercept = 0, color = "grey60") +
  geom_text(aes(label = sig), vjust = -0.6, size = 5) +
  scale_fill_manual(values = c(`TRUE`="#CD5C5C", `FALSE`="#4682B4")) +
  labs(x = "AML subtype", y = "log2 Odds Ratio (TP53_mut / TP53_wt)",
       title = "AML composition differences (celltype_merged)") +
  theme_classic(base_size = 14) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  expand_limits(y = max(stats_glm$CI_high, na.rm = TRUE) + 0.5)
ggsave("AML_glm_bar_celltype_merged.pdf", plot = p_glm, width = 7, height = 4)


# 6) LSC score
stemgenes <- c("AKR1C3","CD34","EMP1","SMIM24","SOCS2","CPXM1","CDK6","DPYSL3","MMRN1","LAPTM4B",
               "ARHGAP22","NYNRIN","ZBTB46","DNMT3B","HOPX","CD96","KIT","SPINK2","MEIS1","GATA2")
seurat_aml <- AddModuleScore(seurat_aml, features = list(stemgenes), name = "LSCscore")

p_lsc <- ggplot(seurat_aml@meta.data, aes(x = celltype_merged, y = LSCscore1, fill = celltype_merged)) +
  geom_boxplot(outlier.size = 0.1) +
  scale_fill_manual(values = cols_aml) +
  labs(title = "LSC score", x = "Cell Type", y = "Score") +
  theme_minimal() +
  theme(plot.title = element_text(size = 18, face = "bold", hjust = 0.5),
        legend.title = element_text(size = 18),
        legend.text = element_text(size = 16),
        axis.text.x = element_text(angle = 45, hjust = 1))
ggsave("box_LSC.pdf", plot = p_lsc, width = 7.5, height = 4)


# 7) Reference mapping (Seurat)
reference <- readRDS("reference.rds")
ref <- reference %>% NormalizeData() %>% RunPCA() %>% RunUMAP(reduction = "pca", return.model = TRUE, dims = 1:30)

anchors <- FindTransferAnchors(reference = ref, query = seurat_aml, dims = 1:30, reference.reduction = "pca")
seurat_aml <- MapQuery(anchorset = anchors, reference = ref, query = seurat_aml,
                       refdata = list(celltype = "cluster_anno_l2"),
                       reference.reduction = "pca", reduction.model = "umap")

ref_umap_df <- as.data.frame(Embeddings(ref, "umap")) %>% mutate(dataset = "Reference", cell_type = ref$cluster_anno_l2)
query_umap_df <- as.data.frame(Embeddings(seurat_aml, "ref.umap")) %>%
  mutate(dataset = "Query", celltype = seurat_aml$celltype_merged, group = seurat_aml$Group)

cols_ref <- c("HSC"="#93ca76","Cycling HSPC"="#cee4ae","MPP"="#f4b3c2","GMP"="#ee827c","Early Myeloid Progenitor"="#89c3eb",
              "Late Myeloid"="#ebf6f7","Neutrophil"="#fde8d0","Monocyte"="#bbbcde","Macrophages"="#bbc8e6","Cycling DCs"="#fef263")

p_ref <- DimPlot(ref, group.by = "cluster_anno_l2", cols = cols_ref, reduction = "umap", raster = TRUE, pt.size = 2) +
  labs(title = "healthy", color = "Cell Types", x = "UMAP 1", y = "UMAP 2") +
  theme_minimal(base_size = 10) +
  theme(plot.title = element_text(size = 18, hjust = 0.5),
        legend.title = element_text(size = 20, face = "plain"),
        legend.text = element_text(size = 20, face = "plain"),
        strip.text = element_text(size = 22, face = "plain"),
        panel.grid = element_blank())
ggsave("Reference_umap.pdf", plot = p_ref, width = 7.5, height = 5)

p_map <- ggplot() +
  geom_point_rast(data = ref_umap_df, aes(x = umap_1, y = umap_2), color = "lightgray", alpha = 0.5, size = 0.5, raster.dpi = 300) +
  geom_point(data = query_umap_df, aes(x = refUMAP_1, y = refUMAP_2, color = celltype), size = 1, alpha = 0.8) +
  scale_color_manual(values = cols_aml) +
  theme_minimal() +
  theme(panel.grid = element_blank(),
        legend.position = "right",
        panel.background = element_rect(fill = "white", colour = "black", linewidth = 0.5)) +
  labs(x = "UMAP 1", y = "UMAP 2", color = "Cell Type")
ggsave("Mapping_query_on_reference.pdf", plot = p_map, width = 7.5, height = 5)

p_map_split <- ggplot() +
  geom_point_rast(data = ref_umap_df, aes(x = umap_1, y = umap_2), color = "lightgray", alpha = 0.5, size = 1, raster.dpi = 300) +
  geom_point_rast(data = query_umap_df, aes(x = refUMAP_1, y = refUMAP_2, color = celltype), size = 1, alpha = 0.8, raster.dpi = 300) +
  facet_wrap(~ group, scales = "free") +
  scale_color_manual(values = cols_aml) +
  theme_minimal() +
  theme(panel.grid = element_blank(),
        legend.position = "right",
        panel.background = element_rect(fill = "white", colour = "black", linewidth = 0.5),
        strip.background = element_rect(fill = "lightblue", colour = "black"),
        strip.text = element_text(face = "bold", size = 12)) +
  labs(x = "UMAP 1", y = "UMAP 2", color = "Cell Type")
ggsave("Mapping_query_on_reference_split.pdf", plot = p_map_split, width = 10, height = 5)


# 8) Healthy trajectory composition (mapped celltype)
metadata <- seurat_aml@meta.data %>%
  tibble::rownames_to_column("cell_id") %>%
  select(cell_id, Group, predicted_celltype = predicted.celltype, mapping_score = predicted.celltype.score)

celltype_ref_levels <- c("HSC","Cycling HSPC","MPP","GMP","Early Myeloid Progenitor","Late Myeloid","Neutrophil","Monocyte","Macrophages","Cycling DCs")

percentage_ref <- metadata %>%
  mutate(predicted_celltype = factor(predicted_celltype, levels = celltype_ref_levels),
         Group = factor(Group, levels = c("TP53_wt","TP53_mut"))) %>%
  count(Group, predicted_celltype, name = "n") %>%
  group_by(Group) %>%
  mutate(percentage = n / sum(n) * 100) %>%
  ungroup()

p_prop_ref <- ggplot(percentage_ref, aes(x = Group, y = percentage, fill = predicted_celltype)) +
  geom_col(color = "white", linewidth = 0.2) +
  scale_fill_manual(values = cols_ref) +
  labs(x = "Experimental Group", y = "Percentage of Cells (%)", title = "Cell Distribution Along Healthy Trajectory") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        plot.title = element_text(hjust = 0.5))
ggsave("Prop_healthy.pdf", plot = p_prop_ref, width = 4.8, height = 6.4)


# 9) Kernel UMAP contrast
source("umap_kernel.R")

plot_data_sub <- FetchData(seurat_aml, vars = c("UMAP_1","UMAP_2","celltype","Group")) %>%
  mutate(umapscaled_1 = scales::rescale(UMAP_1), umapscaled_2 = scales::rescale(UMAP_2))

kernel_tbl <- kde2d_contrast(
  data_tbl = plot_data_sub,
  x = UMAP_1, y = UMAP_2, kernel_group = Group,
  kernel_subsets_a = "TP53_mut", kernel_subsets_b = "TP53_wt"
) %>% filter(value.x > 0.001 & value.y > 0.001)

plot_data_label <- plot_data_sub %>%
  group_by(celltype) %>%
  summarise(UMAP_1 = median(UMAP_1), UMAP_2 = median(UMAP_2),
            umapscaled_1 = median(umapscaled_1), umapscaled_2 = median(umapscaled_2), .groups = "drop")

kernel_umap <- ggplot() +
  geom_point_rast(data = plot_data_sub, aes(umapscaled_1, umapscaled_2),
                  color = "grey90", size = 0.01, alpha = 0.02, raster.dpi = 50) +
  geom_point_rast(data = kernel_tbl, aes(x, y, color = value_quenched),
                  size = 0.01, raster.dpi = 50) +
  geom_point(data = plot_data_label, aes(umapscaled_1, umapscaled_2),
             color = "white", alpha = 0.5, size = 6) +
  geom_text(data = plot_data_label, aes(umapscaled_1, umapscaled_2, label = celltype), color = "black") +
  scale_color_gradient2(low = "grey90", mid = "grey90", midpoint = 0, high = "#C0392B") +
  guides(color = guide_colorbar(label.position = "right", title.position = "top",
                                title.hjust = 0, title.vjust = 1, direction = "vertical")) +
  theme_void() +
  theme(aspect.ratio = 1,
        legend.key.height = unit(0.05, "npc"),
        legend.key.width = unit(0.03, "npc"),
        legend.position = c(1.2, 1),
        legend.justification = c("right", "top"),
        plot.title = element_text(hjust = 0.5, vjust = 0.5, face = "plain", size = 18)) +
  labs(color = "TP53")
kernel_umap
ggsave("kernel_umap_TP53_contrast.pdf", plot = kernel_umap, width = 7, height = 6)
