suppressPackageStartupMessages({
  library(Seurat)
  library(tidyverse)
  library(sciNMF)
  library(RColorBrewer)
  library(paletteer)
  library(ComplexHeatmap)
  library(circlize)
  library(future)
  library(reticulate)
  library(Rmagic)
  library(ggrastr)
  library(ggrepel)
})

save_pdf <- function(file, width = 10, height = 7, expr) {
  pdf(file = file, width = width, height = height, onefile = TRUE)
  on.exit(dev.off(), add = TRUE)
  force(expr)
}

# 1 Load data + Run NMF
seurat_aml <- readRDS("AMLannto.rds")

nmf_wh_list <- RunNMF(
  seurat_aml, group.by = "orig.ident",
  dir.output = "./Result",
  k.range = 4:9, ncore = 4,
  variable.features.n = 10000,
  min.cell = 10,
  seed = 65
)
saveRDS(nmf_wh_list, file = "nmf_wh_list.rds")

save_pdf("IQRPlot.pdf", width = 12, height = 10, {
  IQRPlot(nmf_wh_list, IQR.cut = 0.1, median.cut = 0.02, grid = TRUE)
})

rp_list <- RobustProgram(WH.list = nmf_wh_list, IQR.cut = 0.1, median.cut = 0)
overlap_mat <- OverlapMat(rp_list)

save_pdf("ClusterMetricsPlot.pdf", width = 10, height = 7, {
  ClusterMetricsPlot(
    mat.ovlp = overlap_mat, num.clusters = 1:50,
    distance.clustering = "Intersection",
    max.intersect = 50,
    method.clustering = "ward.D2"
  )
})

pg_clusters <- ClusterPG(mat.ovlp = overlap_mat, cut.num = 11)
print(table(pg_clusters))

# 2) MetaProgram + export MP matrix
if (!exists("df_anno")) df_anno <- NULL
if (!exists("ls_col_anno")) ls_col_anno <- NULL

color_mp <- brewer.pal(12, "Set3")[1:11]

mp_res <- MetaProgram(
  WH.list = nmf_wh_list, cluster.result = pg_clusters,
  color.mp = color_mp,
  show.rownames = FALSE,
  key = "Cell state ",
  min.size.MP = 0,
  annotation = df_anno, color.annotation = ls_col_anno
)

meta_programs <- mp_res$MetaProgram
mp_gene_matrix <- as.data.frame(meta_programs)
write.csv(mp_gene_matrix, file = "MP_matrix.csv")

rp_programs_df <- as.data.frame(rp_list)

# 3) GO enrichment + dotplot + bubble plot
all_genes <- lapply(nmf_wh_list, function(x) rownames(x$W)) %>% reduce(union)
ls_enrich_go <- PGEnricher(meta_programs, gene.set = "GO_BP", universe = all_genes)

go_dot <- EnrichDotPlot(ls_enrich_go, only.top = FALSE, title = "GO_BP")
ggplot2::ggsave("GO_EnrichDotPlot.pdf", plot = go_dot, width = 10, height = 7)

combined_go <- imap_dfr(ls_enrich_go, ~ mutate(.x, module = .y))
write.csv(combined_go, file = "GO_NMF.csv")

Goterm_selected <- combined_go %>%
  filter(pvalue < 0.05) %>%
  mutate(
    Description = factor(Description, levels = unique(Description)),
    logPvalue = -log10(pvalue),
    module = factor(module, levels = paste0("Cell state ", 1:11))
  )

p_go_bubble <- ggplot(Goterm_selected, aes(x = module, y = Description)) +
  geom_point(aes(size = Count, color = logPvalue), alpha = 0.8) +
  scale_size_continuous(name = "Gene Count", range = c(1, 6), breaks = pretty(Goterm_selected$Count)) +
  scale_color_gradient(name = "-log10(pvalue)", low = "navy", high = "#FFBE00") +
  labs(title = "GO Enrichment Bubble Plot", x = "Module", y = "GO Term Description") +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    axis.text.y = element_text(size = 8),
    panel.grid.major = element_line(color = "grey80", linewidth = 0.2),
    panel.grid.minor = element_blank(),
    legend.position = "right",
    plot.title = element_text(hjust = 0.5, face = "bold")
  )

ggsave("GOterm_bubble.pdf", plot = p_go_bubble, width = 7.7, height = 5.2)


# 4) AddModuleScore + visualization
mp_gene_matrix <- read.csv("MP_matrix.csv", header = TRUE, row.names = 1, check.names = FALSE)

mp_features <- lapply(seq_len(ncol(mp_gene_matrix)), function(i) {
  as.character(na.omit(mp_gene_matrix[[i]]))
})
names(mp_features) <- paste0("MP", seq_along(mp_features))

for (i in seq_along(mp_features)) {
  seurat_aml <- AddModuleScore(
    seurat_aml, features = list(mp_features[[i]]),
    name = paste0("MP", i, "_"), ctrl = 50
  )
}

p_feat <- FeaturePlot(
  seurat_aml,
  features = paste0("MP", 1:11, "_1"),
  pt.size = 2, raster = TRUE
) & scale_color_viridis_c(option = "H")
ggsave("Feature_NMF.pdf", plot = p_feat, width = 15, height = 10)

colors_rdbu <- colorRampPalette(rev(brewer.pal(10, "RdBu")))(100)
p_dot <- DotPlot(
  seurat_aml,
  features = paste0("MP", 1:11, "_1"),
  group.by = "orig.ident",
  scale.min = 0, scale = TRUE
) +
  theme_bw() +
  theme(axis.text.x.bottom = element_text(angle = 45, hjust = 1, vjust = 1)) +
  scale_color_gradientn(colors = colors_rdbu)

ggsave("Dot_NMF_Patients.pdf", plot = p_dot, width = 6.2, height = 6.2)


# 5) NMF single-cell heatmap prep
w_list <- imap(nmf_wh_list, ~ as.data.frame(.x[["W"]]))
nmf_vector <- unlist(mp_res[["ls_rp_set"]], use.names = FALSE)

w_list <- map(w_list, ~ .x[, intersect(nmf_vector, colnames(.x)), drop = FALSE])

ref_sample <- names(w_list)[1]
ref_rownames <- rownames(w_list[[ref_sample]])

w_list_aligned <- map(w_list, function(df) {
  out <- matrix(0, nrow = length(ref_rownames), ncol = ncol(df),
                dimnames = list(ref_rownames, colnames(df)))
  common <- intersect(rownames(df), ref_rownames)
  out[common, ] <- as.matrix(df[common, , drop = FALSE])
  as.data.frame(out)
})

gene_df <- do.call(cbind, w_list_aligned)
colnames(gene_df) <- sub("^[^.]+\\.", "", colnames(gene_df))
gene_df <- gene_df[, nmf_vector, drop = FALSE]

genes_union <- unlist(meta_programs, use.names = FALSE)
gene_df <- gene_df[intersect(genes_union, rownames(gene_df)), , drop = FALSE]
anno <- mp_res[["ls_rp_set"]]


# 6) ComplexHeatmap
col_anno_vector <- rep(names(anno), lengths(anno))
names(col_anno_vector) <- unlist(anno)

common_cols <- intersect(colnames(gene_df), names(col_anno_vector))
gene_df <- gene_df[, common_cols, drop = FALSE]
col_anno_subset <- col_anno_vector[common_cols]

gene_mat <- as.matrix(gene_df)
gene_mat[!is.finite(gene_mat)] <- 0

gene_scaled <- t(scale(t(gene_mat)))
gene_scaled[!is.finite(gene_scaled)] <- 0

cell_states <- unique(col_anno_subset)
cell_state_colors <- setNames(colorRampPalette(brewer.pal(8, "Set2"))(length(cell_states)), cell_states)

col_ha <- HeatmapAnnotation(
  CellState = col_anno_subset,
  col = list(CellState = cell_state_colors)
)

col_fun <- colorRamp2(c(-2, 0, 2), c("lightblue", "white", "firebrick"))

target_genes <- c(
  "SOX4","CD34","CDK6","HOPX","FTH1","FTL","SOD2","CD36","DDX17","FUS","TUT4",
  "CXCL8","NFKBIA","JUN","IL1B","GP1BB","GATA1","HMGB1","ZFP36L2","RUNX3","BCL11A",
  "AZU1","ELANE","CTSG","DEFB1","MCM3","MCM7","TYMS","HLA-DRB1","FCER1G","B2M","CD74",
  "ANXA2","AHNAK","RGCC","MKI67","TUBB","TOP2A"
)
gene_indices <- which(rownames(gene_scaled) %in% target_genes)

ht <- Heatmap(
  gene_scaled, name = "Expression",
  col = col_fun,
  top_annotation = col_ha,
  cluster_columns = FALSE, cluster_rows = FALSE,
  show_column_names = FALSE, show_row_names = FALSE,
  use_raster = TRUE, raster_quality = 10,
  right_annotation = rowAnnotation(
    mark = anno_mark(
      at = gene_indices,
      labels = rownames(gene_scaled)[gene_indices],
      link_gp = gpar(col = "black", lwd = 0.5)
    )
  )
)

save_pdf("NMF_gene_heatmap.pdf", width = 12, height = 7, {
  draw(ht)
})



# 7) Assign module label + proportions
score_mat <- seurat_aml@meta.data[, paste0("MP", 1:11, "_1"), drop = FALSE]
idx <- max.col(score_mat, ties.method = "first")
seurat_aml$module <- factor(paste0("MP", idx), levels = paste0("MP", 1:11))
print(table(seurat_aml$module))

cols_mp <- c(
  MP1="#007bbb", MP2="#c53d43", MP3="#E8DAEF", MP4="#ec6d71", MP5="#f4b3c2", MP6="#f39800",
  MP7="#f8e58c", MP8="#dccb18", MP9="#98d98e", MP10="#69b076", MP11="#FDEBD0"
)

plot_module_prop <- function(obj, group_var, file, width, height) {
  df <- obj@meta.data %>%
    mutate(.group = .data[[group_var]]) %>%
    count(.group, module, name = "n")
  p <- ggplot(df, aes(x = .group, y = n, fill = module)) +
    geom_col(position = "fill") +
    theme_bw() +
    theme(
      axis.ticks.length = unit(0.25, "cm"),
      axis.text = element_text(colour = "black"),
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, color = "black")
    ) +
    guides(fill = guide_legend(title = NULL)) +
    scale_fill_manual(values = cols_mp) +
    labs(x = NULL, y = NULL, title = NULL)
  ggsave(file, plot = p, width = width, height = height)
}

if ("Group" %in% colnames(seurat_aml@meta.data)) {
  plot_module_prop(seurat_aml, "Group", "Prop_MP_Group.pdf", width = 3, height = 5)
}
plot_module_prop(seurat_aml, "orig.ident", "Prop_MP_patient.pdf", width = 6.5, height = 4)


# 8) TP53 mut differential
DefaultAssay(seurat_aml) <- "RNA"
plan(multisession, workers = 16)
options(future.globals.maxSize = 30000 * 1024^2)

markers_tp53 <- FindMarkers(seurat_aml, ident.1 = "TP53_mut", group.by = "Group", min.pct = 0.15)
write.csv(markers_tp53, file = "markers_tp53mut.csv")

genes_highlight <- c("HOPX","SPINK2","HLA-DQB1","CD74","CD34","CD99","SOX4","B2M",
                     "BCL2L11","MCL1","FTH1","BIRC3","SOD2","FTL","NFKB1","BTG2")

df_plot <- markers_tp53 %>%
  rownames_to_column("gene") %>%
  arrange(desc(avg_log2FC)) %>%
  mutate(rank = row_number(), highlight = if_else(gene %in% genes_highlight, "highlight", "other"))

p_dge <- ggplot(df_plot, aes(x = rank, y = avg_log2FC)) +
  geom_point_rast(data = filter(df_plot, highlight == "other"),
                  aes(color = avg_log2FC), shape = 16, size = 2, alpha = 0.7) +
  geom_text_repel(data = filter(df_plot, highlight == "highlight"),
                  aes(label = gene), size = 3, max.overlaps = Inf) +
  scale_color_gradient2(low = "#014bbb", mid = "white", high = "firebrick",
                        midpoint = 0, name = "avg_log2FC") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  labs(x = "Rank by log2FC", y = "log2 Fold Change") +
  theme_bw(base_size = 12) +
  theme(panel.grid.major.x = element_blank(), panel.grid.minor.x = element_blank())

ggsave("Dge_fall_mut.pdf", plot = p_dge, width = 4, height = 3.8)

mp_matrix2 <- read.csv("TP53/MP_matrix.csv",
                       row.names = 1, check.names = FALSE)
markers_sig <- markers_tp53 %>% filter(p_val_adj < 0.05)
tp53_up <- rownames(markers_sig[markers_sig$avg_log2FC > 0, , drop = FALSE])

overlap_counts <- map_int(colnames(mp_matrix2), function(state) {
  genes_in_state <- na.omit(mp_matrix2[[state]])
  length(intersect(genes_in_state, tp53_up))
})

tibble_data <- tibble(State = colnames(mp_matrix2), Overlap = overlap_counts) %>%
  mutate(State = gsub("Cell.state.", "MP", State),
         State = factor(State, levels = paste0("MP", 1:11)))

p_overlap <- ggplot(tibble_data, aes(x = State, y = Overlap, fill = State)) +
  geom_col() +
  geom_text(aes(label = Overlap), vjust = -0.3) +
  theme_classic() +
  labs(title = "Overlap with TP53_mut Upregulated Genes", y = "Number of Overlapping Genes") +
  scale_fill_manual(values = cols_mp)

ggsave("Overlap_TP53mut_up.pdf", plot = p_overlap, width = 5, height = 3)

overlap_genes <- map(colnames(mp_matrix2), function(state) {
  genes_in_state <- na.omit(mp_matrix2[[state]])
  intersect(genes_in_state, tp53_up)
})
overlap_df <- imap_dfr(overlap_genes, ~ tibble(state = .y, gene = .x))

states_of_interest <- c("Cell.state.2","Cell.state.3","Cell.state.4","Cell.state.5",
                        "Cell.state.6","Cell.state.7","Cell.state.8","Cell.state.11")
upgenes <- overlap_df %>%
  filter(state %in% states_of_interest) %>%
  distinct(gene) %>%
  pull(gene)
print(upgenes)


# 9) VlnPlot prep: intersect TP53 signature with MP markers
markers_mp <- FindAllMarkers(seurat_aml, assay = "RNA", min.pct = 0.15, group.by = "module", only.pos = TRUE)
write.csv(markers_mp, file = "markers_mp.csv")

markers_tp53_df <- markers_tp53 %>% rownames_to_column("gene")
markers_mp_f <- markers_mp %>% filter(avg_log2FC > 0.5)

mp_direction <- tibble(
  cluster = paste0("MP", 1:11),
  direction = c("down", rep("up", 7), rep("down", 2), "up")
)

intersection_list <- pmap(mp_direction, function(cluster, direction) {
  genes_marker <- if (direction == "up") {
    markers_tp53_df %>% filter(avg_log2FC > 0) %>% pull(gene)
  } else {
    markers_tp53_df %>% filter(avg_log2FC < 0) %>% pull(gene)
  }
  genes_mp <- markers_mp_f %>% filter(cluster == !!cluster) %>% pull(gene)
  intersect(genes_marker, genes_mp)
})

max_len <- max(lengths(intersection_list))
df_out <- as.data.frame(lapply(intersection_list, function(x) c(x, rep(NA, max_len - length(x)))))
names(df_out) <- mp_direction$cluster
write.csv(df_out, file = "TP53_MP_intersections.csv", row.names = FALSE)


