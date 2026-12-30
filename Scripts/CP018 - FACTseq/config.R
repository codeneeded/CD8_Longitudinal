# CP018 FACT-Seq: paths and settings shared by the scripts in this folder.
#
#   source("Scripts/CP018 - FACTseq/config.R")

# ── Root paths ────────────────────────────────────────────────────────────────
PROJ_ROOT   <- path.expand("~/Desktop/Projects")
REPO_DIR    <- file.path(PROJ_ROOT, "Repositories", "CD8_Longitudinal")
SAVED_DIR   <- file.path(REPO_DIR, "saved_R_data")          # gitignored
CR_OUT      <- file.path(PROJ_ROOT, "cellranger_out", "CP018_multi_out",
                         "outs", "per_sample_outs")

# ── Analysis output roots ────────────────────────────────────────────────────
CP018_ANALYSIS <- file.path(REPO_DIR, "Analysis", "CP018")
QC_ROOT        <- file.path(CP018_ANALYSIS, "QC")
CONC_ROOT      <- file.path(CP018_ANALYSIS, "Replicate_Concordance")
INT_ROOT       <- file.path(CP018_ANALYSIS, "Integration")
ANNO_ROOT      <- file.path(CP018_ANALYSIS, "Annotation_Plots")
VDJ_ROOT       <- file.path(CP018_ANALYSIS, "VDJ", "TCR")
HIV_ROOT       <- file.path(CP018_ANALYSIS, "HIV_Specific")

# ── Object checkpoints (qs2) ─────────────────────────────────────────────────
QS_SINGLETS   <- file.path(SAVED_DIR, "CP018_postQC_cellcycle_scDblFinder_singlets.qs2")
QS_INTEGRATED <- file.path(SAVED_DIR, "CP018_RNA_integrated_CCA_MNN.qs2")
QS_WITH_TCR   <- file.path(SAVED_DIR, "CP018_RNA_integrated_CCA_MNN_withTCR.qs2")
QS_ANNOTATED  <- file.path(SAVED_DIR, "CP018_HIVSpecificTCR_annotated.qs2")

# CP003 / TARA objects for cross-referencing (already in saved_R_data)
QS_CP003_ANNOT_FIG3 <- file.path(SAVED_DIR, "cp003_fig3_annotated.qs2")
QS_CP003_ANNOT <- file.path(SAVED_DIR, "seu_CP003_HIVSpecificTCR_annotated.qs2")
QS_TARA_CD8    <- file.path(SAVED_DIR, "TARA_cd8_HEI_annotated_final.qs2")
RDATA_TARA_TCR <- file.path(SAVED_DIR, "TARA_TCR_Combined.RData")

# ── Sample sheet ─────────────────────────────────────────────────────────────
# OCM = on-chip multiplexing barcode. Both timepoints were run in duplicate: 2m = lanes
# 1,2; 90m = lanes 3,4. CellType_Sort is "CD8+" for all four: FACT-Seq sorts
# proliferating (CellTrace-low) CD8+ T cells, and A/B are technical replicates of the
# same sort.
CP018_SAMPLES <- data.frame(
  Sample_Subfolder = c("CP018_2m_A", "CP018_2m_B", "CP018_90m_A", "CP018_90m_B"),
  OCM_Barcode      = c("OB1",        "OB2",        "OB3",         "OB4"),
  Tube_Label       = c("1",          "2",          "3",           "4"),
  Replicate        = c("A",          "B",          "A",           "B"),
  Months           = c(2L,           2L,           90L,           90L),
  CellType_Sort    = "CD8+",
  PID              = "CP018",
  stringsAsFactors = FALSE
)
CP018_SAMPLES$Timepoint <- paste0(CP018_SAMPLES$Months, "m")

# ── Shared aesthetics ────────────────────────────────────────────────────────
TP_COLORS  <- c("2m" = "#4A90D9", "90m" = "#E76F51")
REP_COLORS <- c("A"  = "#52B788", "B"   = "#B07AA1")

# ── QC thresholds (identical to CP003 for comparability) ─────────────────────
QC_MIN_COUNT    <- 500
QC_MIN_FEATURE  <- 600
QC_MIN_COMPLEX  <- 0.80
QC_MAX_MITO     <- 15
QC_MIN_RIBO     <- 5
QC_MAX_HB       <- 20
QC_MAX_PLAT     <- 2
QC_MIN_CELLS_PER_GENE <- 10

# ── HIV-specific definition (CP018) ──────────────────────────────────────────
# FACT-Seq stimulates with HIV peptide and reads out which clonotypes proliferated, so
# clonal expansion defines the call here; no cluster numbers are used. Threshold: n > 2
# (at least 3 cells).
HIV_MIN_CLONE_SIZE   <- 2      # clonalFrequency STRICTLY GREATER than this
HIV_PER_TIMEPOINT    <- TRUE   # count expansion WITHIN a timepoint, not pooled
                               # (pooling lets 2m and 90m cells sum to a "clone"
                               #  that never expanded at either timepoint)
HIV_EXCLUDE_MAIT     <- TRUE   # MAIT TCRs are semi-invariant: unrelated cells
                               # share a clonotype, so expansion is guaranteed
                               # by receptor biology, not antigen response.
                               # Applied by ANNOTATION LABEL, never by number.

# ── Output location policy ───────────────────────────────────────────────────
# Everything the CP018 scripts write goes under Analysis/CP018/; save_png() and
# save_csv() enforce it.
MANUSCRIPT_DIR <- file.path(REPO_DIR, "Manuscript")

assert_not_manuscript <- function(path) {
  ap <- normalizePath(dirname(path), mustWork = FALSE)
  if (startsWith(ap, normalizePath(MANUSCRIPT_DIR, mustWork = FALSE))) {
    stop("REFUSING to write into Manuscript/:\n  ", path,
         "\nCP018 outputs belong under Analysis/CP018/. The published figures\n",
         "stay untouched until we decide how to fold the new panels in.",
         call. = FALSE)
  }
  invisible(TRUE)
}

# ── SeuratExtend: optional, with fallbacks ───────────────────────────────────
# DimPlot2, VlnPlot2 and ClusterDistrBar come from SeuratExtend. If the package is
# absent, fallbacks with base Seurat and ggplot2 are defined under the same names;
# HAS_SEURATEXTEND records which were used.
HAS_SEURATEXTEND <- requireNamespace("SeuratExtend", quietly = TRUE)

if (HAS_SEURATEXTEND) {
  suppressPackageStartupMessages(library(SeuratExtend))
} else {
  message("SeuratExtend not installed - using base Seurat fallbacks for ",
          "DimPlot2 / VlnPlot2 / ClusterDistrBar.")

  DimPlot2 <- function(object, features = NULL, group.by = NULL, reduction = NULL,
                       label = FALSE, cols = NULL, theme = NULL, ncol = NULL,
                       pt.size = NULL, ...) {
    if (!is.null(features)) {
      p <- Seurat::FeaturePlot(object, features = features, reduction = reduction,
                               label = label, ncol = ncol, pt.size = pt.size, ...)
    } else {
      p <- Seurat::DimPlot(object, group.by = group.by, reduction = reduction,
                           label = label, cols = cols, pt.size = pt.size, ...)
    }
    p
  }

  VlnPlot2 <- function(object, features, group.by = NULL, show.mean = FALSE,
                       pt.size = 0, cols = NULL, ...) {
    p <- Seurat::VlnPlot(object, features = features, group.by = group.by,
                         pt.size = pt.size, cols = cols, ...)
    if (isTRUE(show.mean)) {
      p <- p + ggplot2::stat_summary(fun = mean, geom = "point",
                                     size = 2.4, colour = "black")
    }
    # Seurat titles the panel with the raw column name ("Cytotoxicity_score1")
    # and adds a legend that just repeats the x-axis. Clean both up: the caller
    # sets its own title, and the axis already carries the group identity.
    lab <- gsub("_", " ", sub("1$", "", features[1]))
    p + ggplot2::labs(title = lab, x = NULL, y = lab) +
      ggplot2::guides(fill = "none") +
      ggplot2::theme(legend.position = "none",
                     plot.title = ggplot2::element_text(face = "bold", hjust = 0),
                     axis.text.x = ggplot2::element_text(angle = 25, hjust = 1))
  }

  # Stacked composition bar: proportion of each group within each cluster.
  ClusterDistrBar <- function(origin, cluster, reverse = FALSE, normalize = TRUE, ...) {
    df <- as.data.frame(table(cluster = as.character(cluster),
                              origin  = as.character(origin)))
    names(df)[3] <- "n"
    if (isTRUE(normalize)) {
      df <- do.call(rbind, lapply(split(df, df$cluster), function(d) {
        d$frac <- if (sum(d$n) > 0) d$n / sum(d$n) else 0; d }))
      yv <- "frac"; ylab <- "Proportion"
    } else { df$frac <- df$n; yv <- "frac"; ylab <- "Cells" }
    if (isTRUE(reverse)) { tmp <- df$cluster; df$cluster <- df$origin; df$origin <- tmp }
    ggplot2::ggplot(df, ggplot2::aes(x = .data$cluster, y = .data[[yv]],
                                     fill = .data$origin)) +
      ggplot2::geom_col(colour = "black", linewidth = 0.25) +
      ggplot2::labs(x = NULL, y = ylab, fill = NULL) +
      ggplot2::theme_classic(base_size = 12) +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 30, hjust = 1))
  }
}

# ── Canonical clonotype column ────────────────────────────────────────────────
# CT_CANON is the clonotype identifier the scripts use: CTstrict with the D-gene
# convention normalised, stored on the object. Objects that already use ".NA." are
# unchanged by it, and normalise_ct() can be applied repeatedly.
CT_CANON <- "CTstrict_norm"

# Ensure CT_CANON exists on an object, and record which convention it came from
# so provenance travels with the data rather than living in a script comment.
add_ct_canon <- function(obj, verbose = TRUE) {
  md <- obj@meta.data
  if (!"CTstrict" %in% colnames(md)) {
    warning("No CTstrict column - cannot add ", CT_CANON, "; TCR data not attached?")
    return(obj)
  }
  raw <- as.character(md$CTstrict)
  nm  <- normalise_ct(raw)
  obj[[CT_CANON]] <- nm

  has <- !is.na(raw) & raw != "NA" & raw != ""
  n_changed <- sum(has & raw != nm, na.rm = TRUE)
  obj$ct_convention <- if (n_changed > 0) "CR10-style (empty D field, normalised)"
                       else                "CR9/legacy-style (.NA. D field)"
  if (verbose) {
    cat(sprintf("  %s: %d clonotype strings | %d normalised (%.1f%%) | convention: %s\n",
                CT_CANON, sum(has), n_changed,
                if (sum(has)) 100 * n_changed / sum(has) else 0,
                obj$ct_convention[1]))
  }
  obj
}

# Fail loudly if a script reaches a cross-experiment comparison without it.
require_ct_canon <- function(obj, what = "object") {
  if (!CT_CANON %in% colnames(obj@meta.data)) {
    stop(what, " has no ", CT_CANON, " column.\n",
         "Run 0.Normalise_Clonotypes.R first (or call add_ct_canon(obj)).\n",
         "Comparing raw CTstrict across Cell Ranger versions silently returns\n",
         "zero matches - see the normalise_ct() note above.", call. = FALSE)
  }
  invisible(TRUE)
}

# ── Clustering resolution (set after inspecting clustree) ────────────────────
# Clusters smaller than this are dropped before annotation - they cannot
# support a marker test. Raise it if clustering yields extra small clusters.
MIN_CLUSTER_SIZE <- 10

MNN_RES_FINAL <- 0.4   # CP018: chosen from clustree + marker profiling (CP003 used 0.6)
CCA_RES_FINAL <- 0.4

# ── Figure 3 annotation vocabulary (matches the published CP003 figure) ──────
# Keep these names and colours identical to Scripts/3. Manuscript/Figure_3.R so
# a CP018 panel can sit beside the CP003 one without a legend mismatch.
ANNO_ORDER <- c("Naive/Bystander", "Naive (hypoxic)", "Transitional Tem",
                "Activated Stem-like", "Tpex", "TEMRA/Effector",
                "Cycling Effector", "MAIT", "Tex")
# CP018 has no Tex cluster; "Tex" stays in the vocabulary and palette so that CP018 and
# CP003 panels share a legend. "MAIT" is a CP018 cluster.

ANNO_COLS <- c(
  "Naive/Bystander"  = "#2166AC",
  "Naive (hypoxic)"  = "#6BAED6",   # naive surface phenotype + hypoxia response
  "Transitional Tem" = "#1A9850",
  "Activated Stem-like" = "#F4A261",   # CP018 cluster 2 (see note below)
  "Tpex"             = "#E9C46A",
  "TEMRA/Effector"   = "#E63946",
  "Cycling Effector" = "#9D4EDD",
  "MAIT"             = "#00838F",
  "Tex"              = "#6D4C41"
)

HIV_COLS   <- c("Other" = "#E0E0E0", "HIV-Specific TCR" = "#E63946")
PHASE_COLS <- c("G1" = "#AEC6CF", "S" = "#FFD700", "G2M" = "#E63946")

# ══════════════════════════════════════════════════════════════════════════════
# MANUAL STEP — map CP018 MNN clusters onto the annotation vocabulary above.
# Cluster numbering is dataset-specific, so this cannot be inherited from CP003.
# Fill in after reviewing script 3's marker plots and script 5's cluster profile
# (CP018_cluster_profile_for_bystander_call.csv).
#
#   Naive/Bystander   high TCF7/LEF1/SELL/CCR7/IL7R, no clonal expansion
#   Transitional Tem  intermediate; GZMK+, some CCR7
#   Tpex              TCF7+ with TOX/PDCD1 — stem-like exhausted
#   TEMRA/Effector    GZMB/GNLY/PRF1/FGFBP2/CX3CR1 high, TCF7 low
#   Cycling Effector  MKI67/TOP2A/PCNA high, S/G2M phase
#   Tex               TOX/PDCD1/HAVCR2/LAG3/TIGIT high, low stemness
#
# Example once known:
#   CP018_CLUSTER_ANNOTATION <- c("0" = "Naive/Bystander", "1" = "Naive/Bystander",
#                                 "2" = "TEMRA/Effector",  "3" = "Cycling Effector")
CP018_CLUSTER_ANNOTATION <- c(
  "0" = "Naive/Bystander",   # SELL 12.4  CCR7 6.6  TCF7 5.2  IL7R 14.1  GZMB 0.02   n=2404
  "1" = "Transitional Tem",  # GZMK 8.1   XCL1 3.7  TOX 1.2   SELL 2.3   CCR7 1.0    n=496
  "2" = "Activated Stem-like",
  # TCF7 10.0 (highest), ID3 5.66, CD27 6.02, SELL 13.1, CCR7 8.5, LEF1 3.9; CD38 2.81,
  # IL7R 2.50; PDCD1 0.09, TOX 0.62, SLAMF6 0.63. Stem-like and recently activated,
  # without the exhaustion programme of Tpex. Top DE vs naive: XCL2, XCL1, ENTPD1, CD70,
  # KLRC1, DUSP4, HOPX, TNFRSF18.
  "3" = "TEMRA/Effector",    # GNLY 76.5  FGFBP2 4.8 GZMB 5.2  TCF7 1.3              n=426
  "4" = "Cycling Effector",  # MKI67 3.4  GZMB 13.1 LAG3 3.2  97% S/G2M              n=408
  "5" = "Naive/Bystander",   # SELL 12.4  CCR7 6.2  IL7R 14.5                        n=250
  "6" = "MAIT",              # KLRB1 15.3 TRAV1-2 2.7 SLC4A10 1.1 ZBTB16 0.54        n=246
  "7" = "Naive (hypoxic)",
  # Naive surface phenotype (SELL 9.5, CCR7 5.2, IL7R 13.7) with a hypoxia/glycolytic
  # response (MIR210HG, DDIT4, P4HA1, BNIP3, ALDOC, ANKRD37, EGLN1); QC is normal. Kept
  # as a bystander for the HIV-responsive call and labelled separately.
  "8" = "Naive/Bystander"    # SELL 12.6  CCR7 6.3  IL7R 14.5                        n=231
)
# Cluster 9 (2 cells) is dropped in script 3 as a singleton artefact.
# ══════════════════════════════════════════════════════════════════════════════

# ── Namespace conflict guard ─────────────────────────────────────────────────
# Bioconductor packages (S4Vectors, IRanges, SingleCellExperiment) mask several
# dplyr/tidyr verbs. The dplyr/tidyr versions are bound in the global environment, which
# is searched first.
.prefer_verbs <- function(pkg, fns) {
  if (!requireNamespace(pkg, quietly = TRUE)) return(invisible(NULL))
  ns <- asNamespace(pkg)
  for (f in fns) {
    if (exists(f, envir = ns, inherits = FALSE)) {
      assign(f, get(f, envir = ns), envir = globalenv())
    }
  }
}

.prefer_verbs("dplyr", c("count","filter","select","rename","slice","mutate",
                         "summarise","summarize","arrange","group_by","ungroup",
                         "first","last","desc","n","n_distinct","bind_rows",
                         "left_join","inner_join","full_join","transmute",
                         "recode","pull","distinct","across","all_of","case_when",
                         "if_else","lag","lead","between","setdiff","union",
                         "intersect","collapse"))
.prefer_verbs("tidyr", c("pivot_longer","pivot_wider","expand","separate","unite",
                         "replace_na","drop_na","fill","complete"))

# ── Helpers ──────────────────────────────────────────────────────────────────
suppressPackageStartupMessages(library(ggrepel))

mkdirs <- function(...) invisible(lapply(c(...), dir.create,
                                        recursive = TRUE, showWarnings = FALSE))

# ── Plot saving ──────────────────────────────────────────────────────────────
# Publication defaults: ggsave with an explicit canvas in inches at 350 dpi.
FIG_DPI <- 350

# Shared theme: larger type, breathing room, no chart junk.
theme_cp018 <- function(base_size = 16) {
  ggplot2::theme_classic(base_size = base_size) +
    ggplot2::theme(
      plot.title      = ggplot2::element_text(size = base_size * 1.25, face = "bold",
                                              hjust = 0.5, margin = ggplot2::margin(b = 8)),
      plot.subtitle   = ggplot2::element_text(size = base_size * 0.95, hjust = 0.5,
                                              colour = "grey30"),
      axis.title      = ggplot2::element_text(size = base_size * 1.05, face = "bold"),
      axis.text       = ggplot2::element_text(size = base_size * 0.9, colour = "black"),
      axis.text.x     = ggplot2::element_text(angle = 0, hjust = 0.5),
      strip.text      = ggplot2::element_text(size = base_size * 0.95, face = "bold"),
      strip.background= ggplot2::element_rect(fill = "grey92", colour = NA),
      legend.title    = ggplot2::element_text(size = base_size * 0.95, face = "bold"),
      legend.text     = ggplot2::element_text(size = base_size * 0.9),
      plot.margin     = ggplot2::margin(12, 14, 10, 12)
    )
}

# width/height are INCHES (not pixels). Defaults suit a single panel; pass
# larger values for multi-panel patchworks.
save_png <- function(filename, plot_obj, width = 9, height = 6.5,
                     dpi = FIG_DPI, limitsize = FALSE) {
  assert_not_manuscript(filename)
  # Widths and heights above 60 are taken as pixels and converted to inches.
  if (width  > 60) width  <- width  / 200
  if (height > 60) height <- height / 200
  ggplot2::ggsave(filename = filename, plot = plot_obj,
                  width = width, height = height, dpi = dpi,
                  bg = "white", limitsize = limitsize)
}

# Size a multi-panel figure by its panel count so nothing gets crushed.
panel_size <- function(n_panels, ncol = 2, panel_w = 5.0, panel_h = 3.6) {
  nrow <- ceiling(n_panels / ncol)
  c(width = ncol * panel_w, height = nrow * panel_h)
}

# ── CSV export ───────────────────────────────────────────────────────────────
# Every figure should ship the numbers behind it. save_csv() writes to the same
# directory as the plot and echoes the path, so nothing is silently skipped.
save_csv <- function(x, path, row.names = FALSE) {
  assert_not_manuscript(path)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  utils::write.csv(x, path, row.names = row.names)
  message("  [csv] ", basename(path), "  (", nrow(x), " rows)")
  invisible(path)
}

# Cell-level metadata dump: the master table every downstream question can be
# answered from without reloading the Seurat object.
export_metadata <- function(obj, path, extra_cols = NULL) {
  md <- obj@meta.data
  md$cell_barcode <- rownames(md)
  keep <- c("cell_barcode", intersect(
    c("Sample_Subfolder","Sample","Timepoint","Replicate","Timepoint_Rep","OCM_Barcode",
      "nCount_RNA","nFeature_RNA","percent_mito","percent_ribo","log10GenesPerUMI",
      "S.Score","G2M.Score","Phase","scDblFinder.class",
      "predicted.celltype.l1","predicted.celltype.l2",
      "mnn_clusters_rna","cca_clusters_rna","Fig_Annotation",
      "CTgene","CTaa","CTnt","CTstrict","clonalFrequency","clonalProportion","cloneSize",
      "HIV_Specific_TCR","Stemness_score1","Cytotoxicity_score1","Exhaustion_score1",
      "IFN_score1"),
    colnames(md)), extra_cols)
  save_csv(md[, unique(keep), drop = FALSE], path)
}

# Composition table: counts + within-group percentages for any two factors.
composition_table <- function(obj, group, split) {
  md <- obj@meta.data
  tb <- as.data.frame(table(group = md[[group]], split = md[[split]]))
  names(tb) <- c(group, split, "n_cells")
  tb <- tb[tb$n_cells > 0 | TRUE, ]
  tot <- tapply(tb$n_cells, tb[[split]], sum)
  tb$pct_of_sample <- round(100 * tb$n_cells / tot[as.character(tb[[split]])], 2)
  tb
}

# Annotation labels are words ("Activated Stem-like"), not digits, so any plot
# with annotation on the x-axis needs rotated tick labels or they collide.
rotate_x <- function(angle = 35, size = NULL) {
  ggplot2::theme(axis.text.x = ggplot2::element_text(
    angle = angle, hjust = 1, vjust = 1, size = size))
}

# ── UMAP presentation ────────────────────────────────────────────────────────
# tidy_umap() renames the UMAP axes and makes on-plot cluster labels readable.
#
#   tidy_umap(DimPlot(...))                      # legend only (default)
#   tidy_umap(DimPlot(..., label = TRUE))        # keeps labels, adds halo
tidy_umap <- function(p, title = NULL, subtitle = NULL,
                      xlab = "UMAP 1", ylab = "UMAP 2", legend = TRUE) {
  p <- p + ggplot2::labs(x = xlab, y = ylab)
  if (!is.null(title))    p <- p + ggplot2::ggtitle(title)
  if (!is.null(subtitle)) p <- p + ggplot2::labs(subtitle = subtitle)
  p <- p + theme_cp018() +
    ggplot2::theme(
      plot.title.position = "plot",
      plot.title    = ggplot2::element_text(face = "bold", hjust = 0),
      plot.subtitle = ggplot2::element_text(hjust = 0),
      axis.title    = ggplot2::element_text(face = "plain"),
      legend.key    = ggplot2::element_blank())
  if (!legend) p <- p + ggplot2::theme(legend.position = "none")
  p
}

# Cluster labels with a white halo so they stay legible over dense points.
# Use instead of DimPlot(label = TRUE), which has no contrast control.
umap_labels <- function(p, size = 4.2) {
  d   <- p$data
  xy  <- names(d)[1:2]
  grp <- if ("ident" %in% names(d)) "ident" else names(d)[3]
  cen <- stats::aggregate(d[, xy], by = list(lab = d[[grp]]), FUN = stats::median)
  p + ggrepel::geom_label_repel(
        data = cen, ggplot2::aes(x = .data[[xy[1]]], y = .data[[xy[2]]], label = lab),
        inherit.aes = FALSE, size = size, fontface = "bold",
        fill = grDevices::adjustcolor("white", alpha.f = 0.78),
        label.size = 0.15, box.padding = 0.35, seed = 1,
        min.segment.length = 0.2, segment.colour = "grey35")
}

# ── Cross-experiment clonotype matching ──────────────────────────────────────
# Cell Ranger 10.1.0 writes an empty D-gene field where 9.0.1 and the older eCITE-seq
# alignment write "NA":
#
#   CP003 stim (CR 9.0.1)      TRBV6-1.NA.TRBJ2-5.TRBC2;TGTGCC...
#   unstim eCITE-seq (older)   TRBV15.NA.TRBJ2-3.TRBC2;TGTGCC...
#   CP018 stim (CR 10.1.0)     TRBV29-1..TRBJ1-2.TRBC1;TGCAGC...
#
# normalise_ct() makes the two conventions comparable. Normalised CTstrict is used for
# matching: it requires nucleotide sequence and gene calls to agree.
normalise_ct <- function(x) {
  x <- as.character(x)
  x[x == "" | x == "NA"] <- NA_character_
  # empty D-gene field -> explicit NA, applied repeatedly for chained gaps
  for (i in 1:3) x <- gsub("\\.\\.", ".NA.", x, perl = TRUE)
  x
}

# Primary / corroborating matching levels for any cross-experiment comparison.
MATCH_LEVEL_PRIMARY <- "CTstrict_norm"
MATCH_LEVEL_CHECK   <- "CTaa"

# Fail loudly and early if an input object is missing.
require_file <- function(path, what = "input") {
  if (!file.exists(path)) {
    stop(what, " not found:\n  ", path,
         "\nCheck config.R paths, or that the upstream script has been run.",
         call. = FALSE)
  }
  invisible(path)
}

message("CP018 config loaded | ", nrow(CP018_SAMPLES), " libraries | CR_OUT: ", CR_OUT)
