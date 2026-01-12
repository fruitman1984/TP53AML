options(max.print = 500, stringsAsFactors = FALSE, scipen = 999)
suppressPackageStartupMessages({
  library(randomForest)
  library(Seurat)
})


seurat_all <- readRDS("seurat_all.rds")

load("RF1.RData", verbose = TRUE)
load("RF2.RData", verbose = TRUE)

X <- as.matrix(GetAssayData(seurat_all, assay = "RNA", slot = "data"))

align_mat_to_rf <- function(X_mat, gene_rf) {
  keep <- intersect(rownames(X_mat), gene_rf)
  subX <- X_mat[keep, , drop = FALSE]
  miss <- setdiff(gene_rf, rownames(subX))
  if (length(miss)) {
    subX <- rbind(subX, matrix(0, nrow = length(miss), ncol = ncol(subX),
                               dimnames = list(miss, colnames(subX))))
  }
  subX[gene_rf, , drop = FALSE]
}

## 1) RF1: normal BM lineage prediction
genes_rf1 <- rownames(rf.all.inner$importance)
subX_rf1 <- align_mat_to_rf(X, genes_rf1)

rf1_prob <- predict(rf.all.inner, newdata = t(subX_rf1), type = "prob")
rf1_score <- apply(rf1_prob, 1, max)
rf1_class <- colnames(rf1_prob)[max.col(rf1_prob, ties.method = "first")]
names(rf1_score) <- rownames(rf1_prob)
names(rf1_class) <- rownames(rf1_prob)
table(rf1_class)

## 2) RF2: BM+AML lineage prediction
genes_rf2 <- rownames(rf.tumor.inner$importance)
subX_rf2 <- align_mat_to_rf(X, genes_rf2)

rf2_prob <- predict(rf.tumor.inner, newdata = t(subX_rf2), type = "prob")
rf2_score <- apply(rf2_prob, 1, max)
rf2_class <- colnames(rf2_prob)[max.col(rf2_prob, ties.method = "first")]
names(rf2_score) <- rownames(rf2_prob)
names(rf2_class) <- rownames(rf2_prob)
table(rf2_class)

## 3) Output
d_out <- data.frame(
  cell = colnames(X),
  RF1.class = rf1_class[colnames(X)],
  RF1.score = rf1_score[colnames(X)],
  RF2.class = rf2_class[colnames(X)],
  RF2.score = rf2_score[colnames(X)],
  stringsAsFactors = FALSE
)

d_out_full <- cbind(
  d_out,
  setNames(as.data.frame(rf1_prob[d_out$cell, , drop = FALSE]), paste0("RF1.", colnames(rf1_prob))),
  setNames(as.data.frame(rf2_prob[d_out$cell, , drop = FALSE]), paste0("RF2.", colnames(rf2_prob)))
)

write.table(d_out_full, file = "predict_diamante.txt", quote = FALSE, sep = "\t", row.names = FALSE)
save(rf1_prob, rf2_prob, d_out, d_out_full, file = "predict_diamante.RData")


## 4) HSPC RF2 reweighting + add metadata
if ("cell_type" %in% colnames(seurat_all@meta.data)) {
  cells_hspc <- colnames(seurat_all)[seurat_all$cell_type == "HSPC"]
  meta_hspc <- d_out_full[d_out_full$cell %in% cells_hspc, , drop = FALSE]
  rownames(meta_hspc) <- meta_hspc$cell
  
  cols_to_scale <- c("RF2.Prog", "RF2.GMP", "RF2.HSC", "RF2.ProMono", "RF2.ProB")
  cols_to_scale <- intersect(cols_to_scale, colnames(meta_hspc))
  if (length(cols_to_scale)) meta_hspc[, cols_to_scale] <- meta_hspc[, cols_to_scale] * 0.7
  
  rf_cols <- c(
    "RF2.cDC","RF2.GMP","RF2.T","RF2.ProB","RF2.Mono","RF2.Prog","RF2.CTL","RF2.HSC","RF2.lateEry",
    "RF2.ProMono","RF2.pDC","RF2.Plasma","RF2.earlyEry","RF2.B","RF2.NK",
    "RF2.Tumor.HSC","RF2.Tumor.Prog","RF2.Tumor.GMP","RF2.Tumor.ProMono","RF2.Tumor.Mono","RF2.Tumor.cDC"
  )
  rf_cols <- intersect(rf_cols, colnames(meta_hspc))
  
  if (length(rf_cols)) {
    rf_mat <- as.matrix(meta_hspc[, rf_cols, drop = FALSE])
    rf_mat2 <- rf_mat; rf_mat2[is.na(rf_mat2)] <- -Inf
    max_idx <- max.col(rf_mat2, ties.method = "first")
    
    meta_hspc$RF2.score <- rf_mat[cbind(seq_len(nrow(rf_mat)), max_idx)]
    meta_hspc$RF2.class <- sub("^RF2\\.", "", rf_cols[max_idx])
    
    meta_to_add <- meta_hspc[, c("RF2.score", "RF2.class", rf_cols), drop = FALSE]
    seurat_all <- AddMetaData(seurat_all, metadata = meta_to_add)
    
    seurat_all$CellType_RF <- ifelse(grepl("^Tumor\\.", seurat_all$RF2.class), "Leukemia", "Normal")
    print(prop.table(table(seurat_all$RF2.class)))
  }
}

save(seurat_all, file = "seurat_all.RData")
