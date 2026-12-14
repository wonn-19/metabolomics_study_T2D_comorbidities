# PHAI 4-group PCA and PLS-DA in R (ropls = SIMCA-equivalent algorithms; ggplot2 figures)
# install once:  install.packages(c("ggplot2","BiocManager")); BiocManager::install("ropls")
# Same settings as the Python version: log10, UV (auto) scaling, 7-fold CV, 200 permutations,
# optional exclusion list (see excl_file below).
library(ropls); library(ggplot2)

# run from the scripts/ folder; outputs are written to the working directory
d <- read.csv("../data/PHAI_4groups_PQN_ComBat.csv", check.names = FALSE)
# optional exclusions (one Sample ID per line), e.g. ../data/excluded_spectra.txt
excl_file <- ""
if (nzchar(excl_file)) d <- d[!d$Sample %in% readLines(excl_file), ]
grp <- factor(d$Label, levels = c("Healthy","DM","DM_HT","DM_CKD"))
X <- log10(as.matrix(d[, -(1:2)])); rownames(X) <- d$Sample
cols <- c(Healthy="#1f3a5f", DM="#2a9d8f", DM_HT="#e9b44c", DM_CKD="#e76f51")

# ---- PCA (ropls plots are SIMCA-style: Hotelling T2 ellipse, R2X, Q2)
pca <- opls(X, predI = 5, scaleC = "standard", crossvalI = 7, fig.pdfC = "none")
pdf("ropls_PCA.pdf", 9, 8); plot(pca, typeVc = "x-score", parAsColFcVn = grp, parPaletteVc = cols); dev.off()

# ---- PLS-DA (ropls chooses components like SIMCA autofit; permutation test included)
pls <- opls(X, grp, scaleC = "standard", crossvalI = 7, permI = 200, fig.pdfC = "none")
pdf("ropls_PLSDA.pdf", 10, 9); plot(pls, typeVc = c("permutation","overview","x-score","x-loading"),
                                    parAsColFcVn = grp, parPaletteVc = cols); dev.off()
print(getSummaryDF(pls))      # R2X(cum), R2Y(cum), Q2(cum), RMSEE, pre, ort, pR2Y, pQ2
vip <- sort(getVipVn(pls), decreasing = TRUE); print(head(vip, 20))

# ---- ggplot2 score plots with 95% group ellipses
gg <- function(sc, xl, yl, ttl) {
  ggplot(data.frame(sc[, 1:2], Group = grp), aes(sc[,1], sc[,2], colour = Group, fill = Group)) +
    stat_ellipse(geom = "polygon", alpha = .12, level = .95) + stat_ellipse(level = .95) +
    geom_point(size = 1.4, alpha = .75) + scale_colour_manual(values = cols) + scale_fill_manual(values = cols) +
    geom_hline(yintercept = 0, linetype = 3) + geom_vline(xintercept = 0, linetype = 3) +
    labs(x = xl, y = yl, title = ttl) + theme_bw(base_size = 12)
}
m1 <- pca@modelDF; m2 <- pls@modelDF
ggsave("gg_PCA_scores.png", gg(getScoreMN(pca), sprintf("PC1 (%.1f%%)", 100*m1$R2X[1]), sprintf("PC2 (%.1f%%)", 100*m1$R2X[2]), "PCA score plot"), width = 7.5, height = 5.6, dpi = 300)
ggsave("gg_PLSDA_scores.png", gg(getScoreMN(pls), sprintf("t1 (%.1f%%)", 100*m2$R2X[1]), sprintf("t2 (%.1f%%)", 100*m2$R2X[2]), "PLS-DA score plot"), width = 7.5, height = 5.6, dpi = 300)
