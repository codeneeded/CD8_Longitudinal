################################################################################
# Trex epitope annotation of TRB CDR3 sequences at edit distance 0, 1 and 2,
# run on the whole-PBMC object exactly as Figure_2.R does for Figure 2C
# (annotateDB(TARA_ALL, chains = "TRB", edit.distance = 2)), and exported for
# every cell with a clonotype so that scripts 28 and 31 can tabulate it.
#
# The annotation at edit distance 1 and 2 depends on the cells in the object
# (Trex extends database matches to neighbouring CDR3s of the same object), so
# it is run on the whole object and never on a subset.
#
# In : saved_R_data/TARA_ALL_annotated_final.qs2
# Out: Analysis/Participant_Level/epitope_annotation_by_edit_distance.csv.gz
#
# CD8_BASE sets the repository root; CD8_REV_META redirects the output folder.
################################################################################
suppressPackageStartupMessages({library(SeuratObject); library(qs2); library(Trex)})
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

TARA_ALL <- qs_read(file.path(R, "saved_R_data", "TARA_ALL_annotated_final.qs2"))
m <- TARA_ALL@meta.data[, c("orig.ident", "Condition", "CTstrict", "clonalFrequency")]
m$cell <- rownames(m)
m$PID  <- sub("_.*$", "", as.character(m$orig.ident))
for (ed in 0:2) {
  annotated <- annotateDB(TARA_ALL, chains = "TRB", edit.distance = ed)
  m[[paste0("TRB_Epitope.species_ED", ed)]] <- annotated@meta.data[m$cell, "TRB_Epitope.species"]
  cat(sprintf("edit distance %d: %d cells annotated\n", ed, sum(!is.na(m[[paste0("TRB_Epitope.species_ED", ed)]]))))
  rm(annotated)
}
m <- m[!is.na(m$CTstrict), ]
con <- gzfile(file.path(OUT, "epitope_annotation_by_edit_distance.csv.gz"), "w")
write.csv(m[, c("cell", "orig.ident", "PID", "Condition", "CTstrict", "clonalFrequency",
                paste0("TRB_Epitope.species_ED", 0:2))], con, row.names = FALSE)
close(con)
cat(sprintf("%d cells with a clonotype -> epitope_annotation_by_edit_distance.csv.gz\n", nrow(m)))
