################################################################################
# Per-sample mean expression of the genes named for Figure 4E, in expanded CD8 T
# cells of post-ART samples, compared between suppressed and unsuppressed samples
# with the sample as the unit (Wilcoxon rank-sum test on sample means).
#
# Figure 4E tests cells (MAST). This asks whether the named genes also separate
# the groups when each sample counts once.
#
# In : saved_R_data/TARA_cd8_HEI_annotated_final.qs2
# Out: Reviewer_Comments/Tables/Fig4E_per_sample_gene_means.csv
#      Reviewer_Comments/Tables/Fig4E_per_sample_gene_tests.csv
################################################################################
suppressPackageStartupMessages({library(SeuratObject); library(qs2); library(Matrix)})
R <- local({
  b <- Sys.getenv("CD8_BASE"); if (nzchar(b)) return(normalizePath(b))
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  f <- if (length(f)) gsub("~\\+~", " ", f[1]) else tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
  d <- if (length(f) && nzchar(f)) dirname(normalizePath(f)) else getwd()
  while (!dir.exists(file.path(d, "saved_R_data")) && dirname(d) != d) d <- dirname(d)
  if (!dir.exists(file.path(d, "saved_R_data"))) stop("set CD8_BASE to the repository root", call. = FALSE)
  d
})
TAB <- Sys.getenv("CD8_REV_TABLES", file.path(R, "Reviewer_Comments", "Tables"))
dir.create(TAB, recursive = TRUE, showWarnings = FALSE)

GENES <- c(# higher in unsuppressed in Figure 4E
           "TOX", "PDCD1", "HAVCR2", "TIGIT", "CCL3", "CCL4L2", "HSPA1A", "IFI27", "FAS", "HLA-DRA",
           # higher in suppressed in Figure 4E
           "BACH2", "SELL", "S1PR1", "TCF7", "GNLY", "GZMA", "IFIT1", "ISG15", "IFIT3", "MX1")
o <- qs_read(file.path(R, "saved_R_data", "TARA_cd8_HEI_annotated_final.qs2"))
m <- o@meta.data
X <- LayerData(o[["RNA"]], layer = "data")[intersect(GENES, rownames(o[["RNA"]])), rownames(m), drop = FALSE]
keep <- !is.na(m$cloneSize) & m$cloneSize != "Single (0 < X <= 1)" &
        m$Timepoint_Group %in% c("PostART_Suppressed", "PostART_Unsuppressed")
s <- as.character(m$orig.ident[keep])
grp <- tapply(as.character(m$Timepoint_Group[keep]), s, function(z) z[1])
M <- sapply(split(which(keep), s), function(ix) Matrix::rowMeans(X[, ix, drop = FALSE]))
means <- data.frame(sample = colnames(M), ART_group = sub("PostART_", "", grp[colnames(M)]),
                    n_expanded_cells = as.integer(table(s)[colnames(M)]), t(M), check.names = FALSE)
write.csv(means, file.path(TAB, "Fig4E_per_sample_gene_means.csv"), row.names = FALSE)
tests <- do.call(rbind, lapply(rownames(M), function(g) {
  a <- M[g, grp == "PostART_Suppressed"]; b <- M[g, grp == "PostART_Unsuppressed"]
  data.frame(gene = g, median_suppressed = median(a), median_unsuppressed = median(b),
             n_suppressed = length(a), n_unsuppressed = length(b),
             wilcoxon_p = suppressWarnings(wilcox.test(a, b)$p.value),
             suppressed_samples_below_every_unsuppressed = sum(a < min(b)),
             suppressed_samples_above_every_unsuppressed = sum(a > max(b)))
}))
write.csv(tests, file.path(TAB, "Fig4E_per_sample_gene_tests.csv"), row.names = FALSE)
print(tests, digits = 3, row.names = FALSE)
