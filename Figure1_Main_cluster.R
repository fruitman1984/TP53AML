# Figure1 pipeline
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(SeuratWrappers)
})


seurat <- JoinLayers(seurat)
suppressPackageStartupMessages({
  library(SingleCellExperiment)
  library(scDblFinder)
})

DefaultAssay(seurat) <- "RNA"
seurat[["RNA"]] <- as(seurat[["RNA"]], Class = "Assay")
sce <- as.SingleCellExperiment(seurat)
sce <- scDblFinder(sce)
seurat$scDblFinder.class <- colData(sce)$scDblFinder.class

seurat <- PercentageFeatureSet(seurat, "^MT-", col.name = "percent.mt")
seurat <- PercentageFeatureSet(seurat, "^RP[SL]", col.name = "pRP")
seurat <- PercentageFeatureSet(seurat, "^HB[^(P)]", col.name = "pHB")

seurat <- subset(
  seurat,
  nFeature_RNA > 500 & nFeature_RNA < 5000 &
    nCount_RNA > 1000 & percent.mt < 10 &
    scDblFinder.class == "singlet"
)

# 1) Integration + clustering 
suppressPackageStartupMessages(library(future))
future::plan("multisession", workers = 1)

seurat$batch <- seurat$orig.ident
min.batch <- 150
df <- as.data.frame(table(seurat$batch))
colnames(df) <- c("batch", "freq")
min.batch2 <- df %>% filter(freq > min.batch) %>% filter(freq == min(freq)) %>% pull(freq)
if (length(min.batch2) == 0) min.batch2 <- min.batch

seurat$batch <- ifelse(seurat$batch %in% (df %>% filter(freq <= min.batch2) %>% pull(batch) %>% as.character()),
                       "merge", as.character(seurat$batch))
table(seurat$batch)

seurat[["RNA"]] <- split(seurat[["RNA"]], f = seurat$batch)

var.to.regress <- c("percent.mt", "nCount_RNA", "nFeature_RNA")
seurat <- NormalizeData(seurat) %>% FindVariableFeatures() %>%
  ScaleData(vars.to.regress = var.to.regress) %>% RunPCA()

pct <- seurat[["pca"]]@stdev / sum(seurat[["pca"]]@stdev) * 100
cumu <- cumsum(pct)
pc.use <- min(
  which(cumu > 90 & pct < 5)[1],
  sort(which((pct[1:(length(pct)-1)] - pct[2:length(pct)]) > 0.1), decreasing = TRUE)[1] + 1
)
rm(pct, cumu)
options(future.globals.maxSize = 100000 * 1024^6)

seurat <- IntegrateLayers(
  object = seurat,
  method = RPCAIntegration,
  orig.reduction = "pca",
  new.reduction = "rpca",
  verbose = FALSE
)
seurat <- JoinLayers(seurat)

seurat <- RunUMAP(seurat, reduction = "rpca", reduction.name = "umap", dims = 1:pc.use)
seurat <- FindNeighbors(seurat, reduction = "rpca", dims = 1:pc.use)
seurat <- FindClusters(seurat, resolution = seq(0.4, 1.2, 0.1), algorithm = 1)

suppressPackageStartupMessages({
  library(ggplot2)
  library(clustree)
})
clustree(seurat@meta.data, prefix = "RNA_snn_res.")
seurat$seurat_clusters <- seurat$RNA_snn_res.0.4
Idents(seurat) <- "seurat_clusters"
FindAllMarkers(seurat, min.pct = 0.2, only.pos = TRUE) %>% write.csv("markers.csv")

# saveRDS(seurat, "seurat_all.rds")


# Figure1 panels: UMAP / proportions / DotPlot / Galaxy
# seurat <- readRDS("seurat_all.rds")

main.cols <- c(
  "AML"="#D75455","HSPC"="#A0D8EF","DC"="#ddd23b",
  "MSC"="#007BBB","Endothelial"="#F5B800","Pericytes"="#478384",
  "B_cell"="#884898","Plasma"="#706CAA",
  "Neutrophil"="#B7BA6B","Monocyte"="#82AE46","Macrophage"="#00A497",
  "CD4_T"="#D9A441","CD8_T"="#BB5535","NK"="#F5B199"
)
main.order <- names(main.cols)
group.cols <- c("TP53_mut"="#BB5535","TP53_wt"="#007BBB")
group.order <- c("TP53_mut","TP53_wt")

suppressPackageStartupMessages(library(tidydr))

p1 <- DimPlot(
  seurat, cols = main.cols, order = rev(main.order),
  group.by = "cell_type", pt.size = 1.5, raster = TRUE,
  label = TRUE, repel = TRUE, label.box = TRUE, label.color = "white", label.size = 3
) +
  theme_noaxis(
    axis.line.x.bottom = element_line2(id = 1, xlength = 0.2,
                                       arrow = grid::arrow(length = unit(0.15,"inches"), type = "closed")),
    axis.line.y.left = element_line2(id = 2, ylength = 0.2,
                                     arrow = grid::arrow(length = unit(0.15,"inches"), type = "closed")),
    axis.title = element_text(hjust = 0.01)
  )
ggsave("dimplot_all.pdf", p1, width = 8, height = 6)

p2 <- DimPlot(
  seurat, cols = group.cols, order = group.order,
  group.by = "Group", pt.size = 1.5, raster = TRUE,
  label = TRUE, repel = TRUE, label.size = 3
) +
  theme_noaxis(
    axis.line.x.bottom = element_line2(id = 1, xlength = 0.2,
                                       arrow = grid::arrow(length = unit(0.15,"inches"), type = "closed")),
    axis.line.y.left = element_line2(id = 2, ylength = 0.2,
                                     arrow = grid::arrow(length = unit(0.15,"inches"), type = "closed")),
    axis.title = element_text(hjust = 0.01)
  )
ggsave("dimplot_Group.pdf", p2, width = 8, height = 6)

# ----- proportion barplot (Group x cell_type) -----
suppressPackageStartupMessages({
  library(tidyverse)
  library(ggh4x)
})

x <- "Group"
fill <- "cell_type"
x.order <- c("TP53_wt","TP53_mut")
fill.order <- main.order

as.data.frame(table(fill = seurat@meta.data[[fill]], x = seurat@meta.data[[x]])) %>%
  group_by(x) %>% mutate(proportion = Freq / sum(Freq)) %>% ungroup() %>%
  mutate(
    x = factor(x, levels = x.order),
    fill = factor(fill, levels = fill.order)
  ) %>% distinct() %>% na.omit() %>%
  ggplot(aes(x = x, y = proportion, fill = fill)) +
  geom_bar(stat = "identity", alpha = 0.9) +
  scale_fill_manual(values = main.cols) +
  scale_y_continuous(expand = c(0,0), label = scales::percent) +
  labs(x = x, y = "Percentage") +
  theme_classic() +
  theme(
    axis.title.y = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1),
    axis.line.x = element_blank(),
    legend.key.size = unit(0.5,"cm"),
    strip.text.x = element_text(colour = "black"),
    strip.background = element_blank()
  )
ggsave("bar_facet3.pdf", width = 4, height = 6)

# ----- DotPlot markers -----
list_genes <- list(
  AML = c("CD96","IL3RA","DPF2"),
  B_cell = c("TCL1A","CD22","CD79A"),
  CD4_T = c("IL7R","CD28","CCR7"),
  CD8_T = c("GZMK","CD8A","CD8B"),
  DC = c("CD1E","CD1C","CLEC10A"),
  Endothelial = c("ADGRL4","TFF3","CDH5"),
  HSPC = c("PROM1","SPINK2","CD34"),
  Macrophage = c("CD163","C1QA","C1QC"),
  Monocyte = c("FCN1","CD14","VCAN"),
  MSC = c("CXCL12","EGFR","THY1"),
  Neutrophil = c("MMP8","S100P","MMP9"),
  NK = c("KLRF1","KLRC2","KLRC3"),
  Pericytes = c("RGS5","MCAM","CSPG4"),
  Plasma = c("MZB1","JCHAIN","SDC1"),
  Ery_early = c("GATA1","SLC40A1","KLF1"),
  Ery_proliferating = c("ERFE","SPTB","HBM"),
  Erythrocyte = c("HBA2","HBA1","HBB")
)
list_genes <- list_genes[intersect(main.order, names(list_genes))]

seurat$cell_type2 <- factor(seurat$cell_type2, levels = main.order)

DotPlot(seurat, group.by = "cell_type2", features = list_genes, cluster.idents = FALSE) +
  scale_color_gradient2(midpoint = 0, low = "darkgreen", mid = "gray95", high = "#A50026") +
  theme(
    panel.border = element_rect(color = "black"),
    panel.spacing = unit(1,"mm"),
    strip.text = element_blank(),
    strip.placement = "outside",
    axis.line = element_blank(),
    axis.text.x = element_text(angle = 90, hjust = 1)
  ) +
  labs(x = "", y = "")
ggsave("Dotplot_main.pdf", width = 12, height = 4, dpi = 300)

# ----- Galaxy plot -----
suppressPackageStartupMessages({
  library(viridis)
  library(scattermore)
})

reduction <- "umap"
facet <- "Group"
facet_ncol <- 2

data.frame(
  x = Embeddings(seurat, reduction = reduction)[,1],
  y = Embeddings(seurat, reduction = reduction)[,2],
  facet = seurat@meta.data[[facet]]
) %>%
  ggplot(aes(x = x, y = y)) +
  stat_density_2d(aes(fill = ..density..), geom = "raster", contour = FALSE, alpha = 1) +
  geom_scattermore(color = "white", size = 100, alpha = 0.3) +
  scale_fill_viridis(option = "magma", alpha = 1) +
  labs(x = paste0(reduction,"_1"), y = paste0(reduction,"_2")) +
  theme(
    panel.border = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_blank(),
    plot.background = element_rect(fill = "transparent", colour = NA),
    panel.background = element_rect(fill = "transparent", colour = NA)
  ) +
  theme_noaxis(
    axis.line.x.bottom = element_line2(id = 1, xlength = 0.2,
                                       arrow = grid::arrow(length = unit(0.15,"inches"), type = "closed")),
    axis.line.y.left = element_line2(id = 2, ylength = 0.2,
                                     arrow = grid::arrow(length = unit(0.15,"inches"), type = "closed")),
    axis.title = element_text(hjust = 0.01)
  ) +
  facet_wrap(~facet, ncol = facet_ncol) +
  theme(strip.text.x = element_text(colour = "black"), strip.background = element_blank())
ggsave("galaxy_main.pdf", width = 8, height = 4)


# Figure1 clinical oncoplot
suppressPackageStartupMessages({
  library(ComplexHeatmap)
  library(circlize)
})

# mat <- read.csv("clinical/mut.csv", row.names = 1) 
# pdata <- read.csv("clinical/clinical.csv")

mat <- as.matrix(mat)
mat[is.na(mat)] <- ""
mat[mat == "WT"] <- ""
mat <- mat[, c("CEBPA","DNMT3A","ASXL1","IDH2","NPM1","PHF6","U2AF1","NRAS","CBFB..MYH11","MLL.r")]

col <- c("MUT"="#e78ac3","Unknown"="#e9e9e9")
alter_fun <- list(
  background = alter_graphic("rect", fill = "#e9e9e9"),
  MUT = alter_graphic("rect", fill = col["MUT"]),
  Unknown = alter_graphic("rect", fill = col["Unknown"])
)

pdata$Group <- ifelse(pdata$Group %in% c("TP53_wt","TP54_wt","TP55_wt","TP56_wt","TP57_wt"), "TP53_wt", pdata$Group)
TP53_mut <- pdata$orig.ident[pdata$Group == "TP53_mut"]
TP53_wt <- setdiff(pdata$orig.ident, TP53_mut)

pdata_wt <- pdata %>% filter(orig.ident %in% TP53_wt)
mat_wt <- mat[TP53_wt, , drop = FALSE]

ta <- HeatmapAnnotation(
  Age = pdata_wt$Age,
  Gender = pdata_wt$Gender,
  Karyotype = pdata_wt$Karyotype,
  Fusion.gene = pdata_wt$Fusion.gene,
  FAB = pdata_wt$FAB,
  show_annotation_name = TRUE,
  col = list(
    Age = colorRamp2(c(18,49,87), c("#89c3eb","white","#bf242a")),
    Gender = c("female"="#f8b862","male"="#0095d9"),
    Karyotype = c("Complex"="#EC6D71","Normal"="#84B9CB","Others"="#6C848D","Trisomy8"="#82AE46","Unknown"="#e9e9e9"),
    Fusion.gene = c("CBFB::MYH11"="#89C3EB","MLL-r"="#F39800","Normal"="#AACF53","Other"="#6C848D","RUNX1::RUNX1T1"="#9079AD","Unknown"="#e9e9e9","WT"="#A6C8B2"),
    FAB = c("M1"="#C85554","M2"="#EEC362","M4"="#F08300","M5"="#745399")
  ),
  annotation_name_gp = gpar(fontsize = 10)
)

ba <- HeatmapAnnotation(
  celltype = anno_barplot(
    table(seurat$orig.ident, seurat$cell_type) %>% prop.table(1) %>% as.data.frame.array() %>%
      (function(x) x[TP53_wt, names(main.cols)]),
    bar_width = 0.8,
    gp = gpar(fill = main.cols),
    height = unit(200,"pt")
  ),
  col = list(celltype = main.cols)
)

pdf("oncoPrint_TP53_wt.pdf", width = 9, height = 9)
oncoPrint(
  t(mat_wt),
  alter_fun = alter_fun,
  alter_fun_is_vectorized = FALSE,
  col = col,
  top_annotation = ta,
  bottom_annotation = ba,
  show_column_names = TRUE
)
dev.off()

# Figure1 MiloR
suppressPackageStartupMessages({
  library(miloR)
  library(SingleCellExperiment)
  library(ggbeeswarm)
  library(scater)
  library(scales)
  library(forcats)
  library(data.table)
  library(stringr)
})

seurat_m <- subset(seurat, cell_type2 %in% c("HSPC","Plasma","B_cell","CD8_T","NK","CD4_T","Neutrophil","Monocyte","Macrophage","DC"))

group <- "Group"
sample <- "orig.ident"

seurat_m <- NormalizeData(seurat_m) %>% FindVariableFeatures() %>% ScaleData() %>% RunPCA()
seurat_m@meta.data[[group]] <- factor(seurat_m@meta.data[[group]], levels = c("TP53_wt","TP53_mut"))
seurat_m[["RNA"]] <- as(seurat_m[["RNA"]], Class = "Assay")

milo <- Milo(as.SingleCellExperiment(seurat_m))
milo <- buildGraph(milo, k = 30, d = 50)
milo <- makeNhoods(milo, prop = 0.2, k = 30, d = 50, refined = TRUE, refinement_scheme = "graph")
milo <- countCells(milo, meta.data = data.frame(colData(milo)), sample = sample)
milo <- calcNhoodDistance(milo, d = 50)
milo <- buildNhoodGraph(milo)

traj_design <- data.frame(colData(milo))[, c(sample, group)]
traj_design[, sample] <- as.factor(traj_design[, sample])
traj_design <- distinct(traj_design)
rownames(traj_design) <- traj_design[, sample]

da_results <- testNhoods(
  milo,
  design = as.formula(paste0("~", group)),
  design.df = traj_design,
  fdr.weighting = "graph-overlap"
)

reducedDims(milo)$UMAP <- Embeddings(seurat_m, reduction = "umap")[colnames(milo), ]

pdf("milo_sampled.pdf", width = 10, height = 8)
plotNhoodGraphDA(milo, da_results, alpha = 0.1) +
  scale_fill_gradient2(low = "#070091", mid = "lightgrey", high = "#910000",
                       name = "log2FC", limits = c(-5,5), oob = squish)
dev.off()

da_results <- annotateNhoods(milo, da_results, coldata_col = "cell_type2")
plotDAbeeswarm(da_results, group.by = "cell_type2") +
  scale_color_gradient2(low = "#070091", mid = "lightgrey", high = "#910000",
                        limits = c(-5,5), oob = squish) +
  labs(x = "", y = "Log2 Fold Change") +
  theme_bw(base_size = 10) +
  theme(axis.text = element_text(colour = "black"))
ggsave("milo_beeswarm.pdf", width = 5, height = 5)

