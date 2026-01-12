options(max.print = 500, stringsAsFactors = FALSE, scipen = 999)
suppressPackageStartupMessages({
  library(randomForest)
  library(dplyr)
})

load("BM_exp.RData", verbose = TRUE)
load("mutation.Rdata")
load("Anno_merge.RData")

anno_bm <- subset(Anno_merge, PredictionRefined == "normal")
colnames(BM_exp) <- gsub("\\.", "-", colnames(BM_exp))
genes_common <- intersect(rownames(BM_exp), rownames(E))

norm_log1p <- function(mat, genes) {
  m <- mat[genes, , drop = FALSE]
  m <- t(t(m) / colSums(m)) * 1e4
  log(m + 1)
}

X <- norm_log1p(BM_exp, genes_common)
Y <- norm_log1p(E, genes_common)
message("X: ", paste(dim(X), collapse = " x "), " | Y: ", paste(dim(Y), collapse = " x "))

bm_cells <- intersect(rownames(anno_bm), colnames(X))
if (length(bm_cells) < nrow(anno_bm)) anno_bm <- anno_bm[bm_cells, , drop = FALSE]

make_cols <- function(n = 1001) {
  rr <- colorRamp(c("#FFFFFF", "red"))(seq(0, 1, length.out = n))
  apply(rr, 1, \(x) rgb(x[1], x[2], x[3], maxColorValue = 255))
}
cols_grad <- make_cols()

plot_confusion <- function(cm, main, cols = cols_grad) {
  cm2 <- cm[, rownames(cm), drop = FALSE]
  z <- cm2 / rowSums(cm2)
  heatmap(z, Rowv = NA, Colv = NA, scale = "n", zlim = c(0, 1), col = cols, main = main,
          add.expr = text(rep(seq_len(ncol(z)), each = nrow(z)),
                          rep(seq_len(nrow(z)), times = ncol(z)),
                          ifelse(cm2 == 0, NA, cm2)))
  invisible(z)
}

oob_err <- function(cm) {
  cm2 <- cm[, rownames(cm), drop = FALSE]
  1 - sum(diag(cm2)) / sum(cm2)
}

pick_used_genes <- function(rf, top_n = 1000) {
  bv <- rf$forest$bestvar
  bv <- bv[bv != 0]
  nm <- names(sort(table(rownames(rf$importance)[bv]), decreasing = TRUE))
  nm[seq_len(min(top_n, length(nm)))]
}

make_cv_folds <- function(ids, k = 5) split(ids, rep(seq_len(k), length.out = length(ids)))

cv_predict_matrix <- function(rf_list, expr_mat, y_true) {
  pred_list <- lapply(rf_list, function(rf) {
    test_ids <- setdiff(colnames(expr_mat), names(rf$y))
    px <- predict(rf, t(expr_mat[rownames(rf$importance), test_ids, drop = FALSE]), type = "prob")
    yy <- factor(colnames(px)[max.col(px, ties.method = "first")], levels = colnames(px))
    names(yy) <- rownames(px)
    yy
  })
  tab <- table(unlist(pred_list), y_true[unlist(lapply(pred_list, names))])
  tab[, rownames(tab), drop = FALSE]
}


# 1) RF1: train on normal BM
pdf("RF1.pdf", width = 6, height = 6); par(mar = c(4, 4, 4, 4))

expr_genes_bm <- names(which(rowMeans(exp(X) - 1) > 0.01))
message("RF1 expr genes: ", length(expr_genes_bm))

rf1_outer <- randomForest(
  x = t(X[expr_genes_bm, rownames(anno_bm), drop = FALSE]),
  y = factor(anno_bm$CellType, levels = unique(anno_bm$CellType)),
  sampsize = rep(50, length(unique(anno_bm$CellType))),
  ntree = 1000, do.trace = TRUE
)

plot(sort(rf1_outer$importance[, 1], decreasing = TRUE), type = "l"); abline(v = 1000)
image(as.matrix(seq(0, 1, length.out = length(cols_grad))), col = cols_grad, main = "scale")

plot_confusion(rf1_outer$confusion, "BM, outer classifier, OOB confusion matrix")
rf1_oob_err <- oob_err(rf1_outer$confusion); rf1_oob_err

rf1_genes_1k <- pick_used_genes(rf1_outer, 1000)
plot(rf1_outer$importance[rf1_genes_1k, 1])

rf1_inner <- randomForest(
  x = t(X[rf1_genes_1k, rownames(anno_bm), drop = FALSE]),
  y = factor(anno_bm$CellType, levels = unique(anno_bm$CellType)),
  sampsize = rep(50, length(unique(anno_bm$CellType))),
  ntree = 1000, do.trace = TRUE
)

plot_confusion(rf1_inner$confusion, "BM, inner classifier, OOB confusion matrix")
rf1_inner_oob_err <- oob_err(rf1_inner$confusion); rf1_inner_oob_err

y1 <- factor(anno_bm$CellType, levels = unique(anno_bm$CellType))
names(y1) <- rownames(anno_bm)
x1 <- rownames(anno_bm)
folds1 <- make_cv_folds(sample(x1), k = 5)

rf1_cv <- lapply(folds1, function(test_ids) {
  randomForest(
    x = t(X[rf1_genes_1k, setdiff(x1, test_ids), drop = FALSE]),
    y = y1[setdiff(x1, test_ids)],
    sampsize = rep(50, length(unique(y1))),
    ntree = 1000, do.trace = TRUE
  )
})

rf1_cv_mat <- cv_predict_matrix(rf1_cv, X, y1)
write.table(rf1_cv_mat, sep = "\t", quote = FALSE, file = "RF1.cv.txt")

z <- t(t(rf1_cv_mat) / colSums(rf1_cv_mat))
heatmap(z, Rowv = NA, Colv = NA, scale = "n", zlim = c(0, 1), col = cols_grad,
        main = "BM, inner classifier, CV confusion matrix",
        add.expr = text(rep(seq_len(ncol(z)), each = nrow(z)),
                        rep(seq_len(nrow(z)), times = ncol(z)),
                        ifelse(rf1_cv_mat == 0, NA, rf1_cv_mat)))

rf1_cv_err <- 1 - sum(diag(rf1_cv_mat)) / sum(rf1_cv_mat); rf1_cv_err
dev.off()

save(rf1_outer, rf1_inner, rf1_cv, rf1_genes_1k, file = "RF1.RData")

# 2) RF1 classify AML -> a_mut
pdf("RF1.AMLclassify.pdf", width = 6, height = 6); par(mar = c(4, 4, 4, 4))

rf1_prob_aml <- predict(rf1_inner, newdata = t(Y[rownames(rf1_inner$importance), , drop = FALSE]), type = "prob")
rf1_pred_aml <- factor(colnames(rf1_prob_aml)[max.col(rf1_prob_aml, ties.method = "first")], levels = colnames(rf1_prob_aml))
names(rf1_pred_aml) <- rownames(rf1_prob_aml)
barplot(table(rf1_pred_aml), las = 2)

prog2hsc <- character(0)
if (all(c("Prog", "HSC") %in% colnames(rf1_prob_aml))) {
  need_hsc <- max(0, 65 - sum(rf1_pred_aml == "HSC"))
  if (need_hsc > 0 && sum(rf1_pred_aml == "Prog") > 0) {
    prog2hsc <- names(sort(rf1_prob_aml[rf1_pred_aml == "Prog", "HSC"], decreasing = TRUE))[seq_len(min(need_hsc, sum(rf1_pred_aml == "Prog")))]
  }
}

plot(rf1_prob_aml[, "Prog"], rf1_prob_aml[, "HSC"],
     col = ifelse(rownames(rf1_prob_aml) %in% prog2hsc, "red", "black"),
     xlim = c(0, 0.5), ylim = c(0, 0.5), pch = 16); abline(0, 1)

ery2prog <- character(0)
if (all(c("earlyEry", "Prog", "lateEry") %in% colnames(rf1_prob_aml))) {
  ee <- rf1_pred_aml == "earlyEry"
  if (any(ee)) ery2prog <- names(which(rf1_prob_aml[ee, "Prog"] > rf1_prob_aml[ee, "lateEry"]))
}

plot(rf1_prob_aml[, "Prog"], rf1_prob_aml[, "earlyEry"], xlim = c(0, 0.5), ylim = c(0, 0.5),
     col = ifelse(rownames(rf1_prob_aml) %in% ery2prog, "red", "black"), pch = 16)
plot(rf1_prob_aml[, "Prog"], rf1_prob_aml[, "lateEry"], xlim = c(0, 0.5), ylim = c(0, 0.5),
     col = ifelse(rownames(rf1_prob_aml) %in% ery2prog, "red", "black"), pch = 16)

keep_types <- c("HSC", "Prog", "GMP", "ProMono", "Mono", "cDC")
a_mut <- split(names(rf1_pred_aml), rf1_pred_aml)
a_mut <- a_mut[intersect(keep_types, names(a_mut))]
a_mut$HSC <- unique(c(a_mut$HSC, prog2hsc))
a_mut$Prog <- setdiff(unique(c(a_mut$Prog, ery2prog)), prog2hsc)
lengths(a_mut)

dev.off()


# 3) RF2: train on BM + AML subset
pdf("RF2.pdf", width = 6, height = 6); par(mar = c(4, 4, 4, 4))

a2 <- c(split(rownames(anno_bm), anno_bm$CellType)[unique(anno_bm$CellType)], Tumor = a_mut)
message("a2 sizes:"); print(lengths(a2))

XY <- cbind(X, Y[rownames(X), , drop = FALSE])[, unlist(a2), drop = FALSE]
message("XY: ", paste(dim(XY), collapse = " x "))

expr_genes_xy <- names(which(rowMeans(exp(XY) - 1) >= 0.01))
message("RF2 expr genes: ", length(expr_genes_xy))

y2_full <- factor(rep(names(a2), lengths(a2)), levels = names(a2))
names(y2_full) <- unlist(a2)
x2 <- unlist(a2)

rf2_outer <- randomForest(
  x = t(XY[expr_genes_xy, x2, drop = FALSE]),
  y = y2_full,
  sampsize = rep(50, length(a2)),
  ntree = 1000, do.trace = TRUE
)

plot_confusion(rf2_outer$confusion, "BM+mut, outer classifier, OOB confusion matrix")
rf2_oob_err <- oob_err(rf2_outer$confusion); rf2_oob_err

rf2_genes_1k <- pick_used_genes(rf2_outer, 1000)
plot(rf2_outer$importance[rf2_genes_1k, 1])

rf2_inner <- randomForest(
  x = t(XY[rf2_genes_1k, x2, drop = FALSE]),
  y = y2_full,
  sampsize = rep(50, length(a2)),
  ntree = 1000, do.trace = TRUE
)

plot_confusion(rf2_inner$confusion, "BM+mut, inner classifier, OOB confusion matrix")
rf2_inner_oob_err <- oob_err(rf2_inner$confusion); rf2_inner_oob_err

folds2 <- make_cv_folds(sample(x2), k = 5)

rf2_cv <- lapply(folds2, function(test_ids) {
  randomForest(
    x = t(XY[rf2_genes_1k, setdiff(x2, test_ids), drop = FALSE]),
    y = y2_full[setdiff(x2, test_ids)],
    sampsize = rep(50, length(unique(y2_full))),
    ntree = 1000, do.trace = TRUE
  )
})

rf2_cv_mat <- cv_predict_matrix(rf2_cv, XY, y2_full)
write.table(rf2_cv_mat, sep = "\t", quote = FALSE, file = "RF2.cv.txt")

z <- t(t(rf2_cv_mat) / colSums(rf2_cv_mat))
heatmap(z, Rowv = NA, Colv = NA, scale = "n", zlim = c(0, 1), col = cols_grad,
        main = "BM+mut, inner classifier, CV confusion matrix",
        add.expr = text(rep(seq_len(ncol(z)), each = nrow(z)),
                        rep(seq_len(nrow(z)), times = ncol(z)),
                        ifelse(rf2_cv_mat == 0, NA, rf2_cv_mat)))

rf2_cv_err <- 1 - sum(diag(rf2_cv_mat)) / sum(rf2_cv_mat); rf2_cv_err
dev.off()

save(rf2_outer, rf2_inner, rf2_cv, rf2_genes_1k, file = "RF2.RData")
