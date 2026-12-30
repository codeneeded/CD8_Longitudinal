################################################################################
# Export per-cell metadata of the annotated objects as compressed CSV, so the
# participant-level statistics and the Source Data workbook (scripts 25-32) run
# without loading Seurat objects. The whole-PBMC export carries the WNN UMAP
# coordinates of every cell (Supplementary Figure S1B).
#
# In : saved_R_data/TARA_cd8_HEI_annotated_final.qs2   (re-clustered HEI CD8, Figures 4-5)
#      saved_R_data/TARA_ALL_annotated_final.qs2       (whole PBMC, Figures 1-2)
#      saved_R_data/CP003_CP018_integrated.qs2         (FACT-seq, Figure 3)
# Out: Analysis/Participant_Level/cell_metadata_CD8_HEI.csv.gz
#      Analysis/Participant_Level/cell_metadata_PBMC.csv.gz
#      Analysis/Participant_Level/cell_metadata_FACTseq.csv.gz
#
# CD8_BASE sets the repository root; CD8_REV_META redirects the output folder.
################################################################################
suppressPackageStartupMessages({library(SeuratObject); library(qs2)})
R <- local({
  b <- Sys.getenv("CD8_BASE"); if (nzchar(b)) return(normalizePath(b))
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  f <- if (length(f)) gsub("~\\+~", " ", f[1]) else tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
  d <- if (length(f) && nzchar(f)) dirname(normalizePath(f)) else getwd()
  while (!dir.exists(file.path(d, "saved_R_data")) && dirname(d) != d) d <- dirname(d)
  if (!dir.exists(file.path(d, "saved_R_data"))) stop("set CD8_BASE to the repository root", call. = FALSE)
  d
})
OUT <- Sys.getenv("CD8_REV_META", file.path(R, "Analysis", "Participant_Level"))
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

export_meta <- function(object_file, cols, out_file, reduction = NULL) {
  o <- qs_read(file.path(R, "saved_R_data", object_file))
  m <- o@meta.data
  m$cell <- rownames(m)
  if (!is.null(reduction)) {
    e <- Embeddings(o[[reduction]])[rownames(m), 1:2]
    m$UMAP1 <- round(e[, 1], 4); m$UMAP2 <- round(e[, 2], 4); cols <- c(cols, "UMAP1", "UMAP2")
  }
  if (!"PID" %in% colnames(m)) m$PID <- sub("_.*$", "", as.character(m$orig.ident))
  keep <- intersect(c("cell", cols), colnames(m))
  miss <- setdiff(cols, colnames(m)); if (length(miss)) message("  not in ", object_file, ": ", paste(miss, collapse = ", "))
  con <- gzfile(file.path(OUT, out_file), "w"); on.exit(close(con))
  write.csv(m[, keep], con, row.names = FALSE)
  cat(sprintf("%s: %d cells, %d columns -> %s\n", object_file, nrow(m), length(keep), out_file))
}
base_cols <- c("orig.ident", "PID", "Condition", "Timepoint_Group", "Age", "Viral_Load_num",
               "CTstrict", "clonalFrequency", "cloneSize")
export_meta("TARA_cd8_HEI_annotated_final.qs2", c(base_cols, "CD8_Annotation"), "cell_metadata_CD8_HEI.csv.gz")
export_meta("TARA_ALL_annotated_final.qs2",     c(base_cols, "Annotation"),     "cell_metadata_PBMC.csv.gz",
            reduction = "wnn.umap")
# FACT-seq stimulation dataset (Figure 3): library and clonotype of every cell
export_meta("CP003_CP018_integrated.qs2", c("participant", "Sample", "CTstrict", "clonalFrequency"),
            "cell_metadata_FACTseq.csv.gz")
