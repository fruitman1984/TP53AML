suppressPackageStartupMessages({
  library(Seurat)
  library(tidyverse)
  library(ggplot2)
})

setwd(".../Normal")
seurat_niche <- readRDS(".../seurat_niche.rds")

seurat_niche <- subset(
  seurat_niche,
  nFeature_RNA > 500 & nFeature_RNA < 5000 & nCount_RNA > 1000 & percent.mt < 10 & scDblFinder.class == "singlet"
)
seurat_niche <- subset(seurat_niche, orig.ident %in% c("sampleA","sampleB","sampleC","sampleD","sampleE","sampleF"))

seurat_niche@assays$RNA$scale.data <- NULL
seurat_niche <- JoinLayers(seurat_niche)
seurat_niche <- split(seurat_niche, f = seurat_niche$orig.ident) |>
  NormalizeData(normalization.method = "LogNormalize", scale.factor = 1e4) |>
  FindVariableFeatures(nfeatures = 2000) |>
  ScaleData(vars.to.regress = c("nCount_RNA", "percent.mt"))

seurat_niche <- FindNeighbors(seurat_niche, reduction = "integrated.dr", dims = 1:50, k.param = 20)
seurat_niche <- FindClusters(seurat_niche, resolution = 1)
seurat_niche <- RunUMAP(seurat_niche, dims = 1:50, reduction = "integrated.dr", reduction.name = "umap")
DimPlot(seurat_niche, group.by = "seurat_clusters", label = TRUE, split.by = "Group")

seurat_niche <- JoinLayers(seurat_niche)
niche_markers <- FindAllMarkers(seurat_niche, only.pos = TRUE, min.pct = 0.1)
write.csv(niche_markers, file = "niche_markers.csv", row.names = FALSE)

prop_df <- as.data.frame(prop.table(table(seurat_niche$seurat_clusters, seurat_niche$Group), margin = 2))
colnames(prop_df) <- c("cluster", "group", "proportion")
ggplot(prop_df, aes(group, proportion, fill = cluster)) +
  geom_bar(stat = "identity", position = "fill") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.title = element_blank())
ggsave("cluster_prop_by_group.pdf", width = 4, height = 4)

msc_sets <- list(
  MSC_Progenitor   = c("PDGFRA","PDGFRB","THY1","NT5E"),
  MSC_Chondrogenic = c("SOX9","COL2A1","ACAN"),
  MSC_Osteogenic   = c("RUNX2","SPP1","BGLAP"),
  MSC_Adipogenic   = c("PPARG","FABP4","ADIPOQ"),
  MSC_Fibroblastic = c("COL1A1","COL1A2","DCN")
)
walk(msc_sets, \(g) DotPlot(seurat_niche, features = g) + theme(axis.text.x = element_text(angle = 45, hjust = 1)))

Idents(seurat_niche) <- "seurat_clusters"
major_map <- c("MSC_THY1","MSC_SOX4","MSC_Adipo","Osteoblast","MSC_Adipo","AEC","MSC_THY1","MSC_Adipo","SEC","Pericytes")
names(major_map) <- levels(seurat_niche)
seurat_niche <- RenameIdents(seurat_niche, major_map)
seurat_niche$celltype2 <- Idents(seurat_niche)

seurat_niche$celltype2 <- factor(seurat_niche$celltype2, levels = c("MSC_THY1","MSC_SOX4","MSC_Adipo","Osteoblast","Pericytes","AEC","SEC"))
Idents(seurat_niche) <- "celltype2"
saveRDS(seurat_niche, file = "seurat_niche_annot.rds")

col_niche <- c(
  MSC_THY1 = "#FADBD8", MSC_SOX4 = "#F1948A", MSC_Adipo = "#E8DAEF",
  Osteoblast = "#CD6155", Pericytes = "#ABEBC6", AEC = "#F39C12", SEC = "#F9E79F"
)

DimPlot(seurat_niche, group.by = "celltype2", cols = col_niche, raster = TRUE, pt.size = 4)
ggsave("niche_umap.pdf", width = 5, height = 4)
DimPlot(seurat_niche, group.by = "celltype2", cols = col_niche, raster = TRUE, pt.size = 4, split.by = "Group")
ggsave("niche_umap_split.pdf", width = 7.5, height = 4)

Idents(seurat_niche) <- "celltype2"
marker_panel <- list(
  PanMES     = c("PDGFRA","VIM","CXCL12","LEPR"),
  MSC_THY1   = c("THY1","APOE","COL6A3"),
  MSC_SOX4   = c("SOX4","RUNX1","FOS"),
  MSC_Adipo  = c("CEBPA","PPARG","LPL","APOD"),
  Osteoblast = c("RUNX2","SP7","IBSP","BGLAP"),
  Pericytes  = c("CSPG4","MCAM","ACTA2","DES"),
  EC         = c("CDH5","CD34","KDR"),
  AEC        = c("SEMA3G","NEBL","LINC00639","ARL15","PCSK5"),
  SEC        = c("NR2F2","EPHB4","DNASE1L3","NRP2","MIR99AHG","GPM6A","ACKR1","ZNF385D","SELE","AKAP12")
)

DotPlot(seurat_niche, features = marker_panel, cluster.idents = FALSE) +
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
ggsave("niche_dotplot.pdf", width = 12, height = 4, dpi = 300)

support_factors <- c("TGFB1","TNFRSF11B","CDH2","SPP1","DLL1","DLL4","JAG1","JAG2","SELE","SELP","SELPLG",
                     "FLT3LG","CSF1","CXCL12","KITLG","VCAM1","TNFSF11","IL6","IL7","PTN","FGF1","FGF2",
                     "NGF","ANGPT1","ANGPT2","IGF1")
DotPlot(seurat_niche, features = support_factors) +
  theme_bw() +
  scale_color_viridis_c(option = "plasma") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave("support_factors_dotplot.pdf", width = 7, height = 3)

seurat_msc <- subset(seurat_niche, celltype2 %in% c("MSC_THY1","MSC_SOX4","MSC_Adipo","Osteoblast","Pericytes"))
um <- Embeddings(seurat_msc, reduction = "umap")
seurat_msc <- subset(seurat_msc, cells = rownames(um)[um[, "umap_1"] <= 10])

DimPlot(seurat_msc, group.by = "celltype2", cols = col_niche, raster = TRUE, pt.size = 5)
ggsave("msc_umap.pdf", width = 5, height = 4)
DimPlot(seurat_msc, group.by = "celltype2", cols = col_niche, raster = TRUE, pt.size = 6, split.by = "Group")
ggsave("msc_umap_split.pdf", width = 7, height = 4)


## cell chat ---------
suppressPackageStartupMessages({
  library(Seurat)
  library(tidyverse)
  library(CellChat)
  library(patchwork)
})


seurat_biospy <- readRDS("seurat_biospy.rds")

seurat_biospy <- subset(
  seurat_biospy,
  nFeature_RNA > 500 & nFeature_RNA < 5000 & nCount_RNA > 1000 & percent.mt < 10 & scDblFinder.class == "singlet"
)

seurat_biospy$celltype3 <- ifelse(
  seurat_biospy$cell_type %in% c("MSC","Pricytes","Endothelial"),
  as.character(seurat_biospy$celltype2),
  as.character(seurat_biospy$cell_type)
)

celltype_levels <- c(
  "AML","HSPC","CD4_T","CD8_T","NK","B_cell","Plasma","Monocyte","Macrophage","Neutrophil","DC",
  "MSC_THY1","MSC_SOX4","MSC_Adipo","Osteoblast","Pricytes","AEC","SEC"
)
seurat_biospy$celltype3 <- factor(seurat_biospy$celltype3, levels = celltype_levels)

seurat_biospy <- JoinLayers(seurat_biospy)
data_input <- GetAssayData(seurat_biospy, assay = "RNA", slot = "data")

Idents(seurat_biospy) <- "celltype3"
labels <- Idents(seurat_biospy)
meta_labels <- data.frame(labels = labels, row.names = names(labels))

cellchat <- createCellChat(object = data_input)
cellchat <- addMeta(cellchat, meta = meta_labels, meta.name = "labels")
cellchat <- setIdent(cellchat, ident.use = "labels")

CellChatDB <- CellChatDB.human
cellchat@DB <- subsetDB(CellChatDB, search = "Secreted Signaling")

cellchat <- subsetData(cellchat)
future::plan("multisession", workers = 3)
options(future.globals.maxSize = 30000 * 1024^2)

cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- smoothData(cellchat, adj = PPI.human)

cellchat <- computeCommunProb(cellchat, raw.use = TRUE)
cellchat <- filterCommunication(cellchat, min.cells = 0)
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)

groupSize <- as.numeric(table(cellchat@idents))

pdf("network_all.pdf", width = 16, height = 8)
par(mfrow = c(1, 2), xpd = TRUE)
netVisual_circle(cellchat@net$count, vertex.weight = groupSize, weight.scale = TRUE, label.edge = FALSE,
                 title.name = "Number of interactions")
netVisual_circle(cellchat@net$weight, vertex.weight = groupSize, weight.scale = TRUE, label.edge = FALSE,
                 title.name = "Interaction weights/strength")
dev.off()

netVisual_bubble(cellchat, sources.use = 1:16, targets.use = 1:16, remove.isolate = FALSE)
netVisual_bubble(cellchat, sources.use = c(3, 6, 7, 8, 10, 13, 14, 15), targets.use = 1:16, remove.isolate = FALSE)

cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")
gg1 <- netAnalysis_signalingRole_scatter(cellchat)
gg2 <- netAnalysis_signalingRole_scatter(cellchat, signaling = "GALECTIN")
gg1 + gg2

ht1 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "outgoing")
ht2 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "incoming")
ht1 + ht2

suppressPackageStartupMessages({
  library(NMF)
  library(ggalluvial)
  library(uwot)
})

selectK(cellchat, pattern = "outgoing")
nPatterns_out <- 4
cellchat <- identifyCommunicationPatterns(cellchat, pattern = "outgoing", k = nPatterns_out)
netAnalysis_river(cellchat, pattern = "outgoing")
netAnalysis_dot(cellchat, pattern = "outgoing")

selectK(cellchat, pattern = "incoming")
nPatterns_in <- 3
cellchat <- identifyCommunicationPatterns(cellchat, pattern = "incoming", k = nPatterns_in)
netAnalysis_river(cellchat, pattern = "incoming")
netAnalysis_dot(cellchat, pattern = "incoming")

cellchat <- computeNetSimilarity(cellchat, type = "functional")
cellchat <- netEmbedding(cellchat, type = "functional", umap.method = "uwot")
cellchat <- netClustering(cellchat, type = "functional")
netVisual_embedding(cellchat, type = "functional", label.size = 3.5)

cellchat <- computeNetSimilarity(cellchat, type = "structural")
cellchat <- netEmbedding(cellchat, type = "structural", umap.method = "uwot")
cellchat <- netClustering(cellchat, type = "structural")
netVisual_embedding(cellchat, type = "structural", label.size = 3.5)
netVisual_embeddingZoomIn(cellchat, type = "structural", nCol = 2)

saveRDS(cellchat, file = "seurat_biospy_cellchat.rds")
