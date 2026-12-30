# Definition of the alpha-beta CD8 cells used in the two-participant panels
# (CP003_CP018_integrated.qs2). Sourced by scripts 13-17. Removed, in this order:
#   1. joint cluster 10: heat-shock genes (HSPA1A/HSPA1B)
#   2. joint cluster 8: CD4-expressing activated cells and low-quality cells
#   3. MAIT: TRAV1-2 joined to TRAJ33, TRAJ12 or TRAJ20 (the receptor the Va7.2 antibody
#      detects in the main analysis; FACT-seq has no antibody data)
#   4. gamma-delta: TRDC at >= 2 UMI in a cell with no TCR alpha chain recovered. Cells
#      without a recovered alpha chain and without TRDC are kept.
# TRGV9 is not used as a gamma-delta marker because alpha-beta T cells transcribe it.

joint_exclusion <- function(o) {
  m <- o@meta.data
  aa <- as.character(m$CTaa); aa[is.na(aa)] <- "NA"
  a_part <- sub("_.*$", "", aa)
  has_alpha <- a_part != "NA" & nzchar(a_part)
  gen <- as.character(m$CTgene); gen[is.na(gen)] <- ""
  mait <- grepl("(^|;)TRAV1-2\\.TRAJ(33|12|20)", sub("_.*$", "", gen))
  trdc <- as.numeric(GetAssayData(o, assay = "RNA", layer = "counts")["TRDC", rownames(m)])
  gd <- !has_alpha & trdc >= 2
  cl <- as.character(m$joint_clusters)
  why <- ifelse(cl == "10", "Heat-shock cluster",
         ifelse(cl == "8",  "CD4-expressing and low-quality cluster",
         ifelse(mait,       "MAIT (TRAV1-2 with TRAJ33/12/20)",
         ifelse(gd,         "Gamma-delta (TRDC, no TCR alpha chain)", NA))))
  setNames(why, rownames(m))
}
joint_keep <- function(o) { w <- joint_exclusion(o); names(w)[is.na(w)] }
