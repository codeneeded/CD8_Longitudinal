# vRNA-positive cells on the whole-PBMC UMAP. Cells are matched on orig.ident and barcode.
#
# Out: Reviewer_Comments/Figures/R1M3_05_HIV_cohort_UMAP_overlay.png (+ source CSV)

suppressPackageStartupMessages({
  library(Seurat); library(qs2); library(dplyr); library(ggplot2); library(ggrepel)
})
source("config_revision.R")

pos <- read.csv(file.path(REV_TAB, "HIV_cohort_positive_cells.csv"),
                check.names = FALSE, stringsAsFactors = FALSE)
cat("vRNA-positive cells to place:", nrow(pos), "\n")

seu <- qs_read(QS_ALL)
md  <- seu@meta.data
md$barcode <- sub("^.*_", "", rownames(md))
stopifnot(all(grepl("^[ACGT]+-[0-9]+$", md$barcode)))

emb <- Embeddings(seu, reduction = "wnn.umap")
md$UMAP1 <- emb[, 1]; md$UMAP2 <- emb[, 2]

key_md  <- paste(as.character(md$orig.ident), md$barcode, sep = "|")
key_pos <- paste(pos$sample, pos$barcode, sep = "|")
ix <- match(key_pos, key_md)
cat("matched into the published object:", sum(!is.na(ix)), "of", nrow(pos), "\n")
if (!any(!is.na(ix)))
  stop("no vRNA-positive cell joined the object - check the barcode key", call. = FALSE)

hit <- pos[!is.na(ix), ]
hit$UMAP1 <- md$UMAP1[ix[!is.na(ix)]]
hit$UMAP2 <- md$UMAP2[ix[!is.na(ix)]]
hit$lineage <- as.character(md$Annotation[ix[!is.na(ix)]])

bg <- data.frame(UMAP1 = md$UMAP1, UMAP2 = md$UMAP2)

# One mark per cell, plain red, as the house rule requires: no size or shape
# encoding of burden, which needs extra legends and is better read off the table.
p <- ggplot() +
  geom_point(data = bg, aes(UMAP1, UMAP2), colour = "grey86", size = 0.25, stroke = 0) +
  geom_point(data = hit, aes(UMAP1, UMAP2), colour = "#C00000", size = 3.4, stroke = 0) +
  ggrepel::geom_text_repel(
    data = hit[hit$viral_UMI >= 3, ],
    aes(UMAP1, UMAP2, label = paste0(sample, " (", viral_UMI, ")")),
    size = 4.4, colour = "grey15", box.padding = 0.7, min.segment.length = 0,
    segment.colour = "grey55", max.overlaps = Inf, seed = 1) +
  coord_equal() +
  # 32 cells carry viral reads; 17 of them passed QC into the annotated object and have
  # UMAP coordinates. Both numbers go in the title.
  labs(title = paste0("HIV-1 transcript-positive cells on the published UMAP"),
       subtitle = paste0(nrow(hit), " of ", nrow(pos), " vRNA-positive cells retained in the ",
                         "annotated object (", format(nrow(md), big.mark = ","),
                         " cells); the other ", nrow(pos) - nrow(hit),
                         " were removed by quality control"),
       x = "UMAP 1", y = "UMAP 2") +
  theme_classic(base_size = 15) +
  theme(plot.title = element_text(face = "bold", size = 17),
        plot.subtitle = element_text(size = 13, colour = "grey25"),
        axis.text = element_blank(), axis.ticks = element_blank())

save_fig("R1M3_05_HIV_cohort_UMAP_overlay", p, width = 10, height = 8.4)
save_src("R1M3_05_HIV_cohort_UMAP_overlay",
         hit[, c("sample", "barcode", "viral_UMI", "subB", "subC",
                 "lineage", "pct_of_transcriptome", "UMAP1", "UMAP2")])

cat("\nplaced", nrow(hit), "cells;",
    nrow(pos) - nrow(hit), "were removed by quality control before annotation\n")
cat("lineages carrying a vRNA-positive cell:\n")
print(sort(table(hit$lineage), decreasing = TRUE))
