################################################################################
# Exhaustion vs viral load (Figure 5F) and stemness vs viral load
# (Supplementary Figure S11D), drawn as in Figure_5.R and Supliment_4_9.R but
# with the viral load at the sampled visit as listed in Supplementary Table S1.
#
# The per-sample means and viral loads are those written by script 25, so the
# panels and the statistics of Supplementary Table S6 use the same values.
#
# In : Reviewer_Comments/Tables/Table3_per_sample_module_scores.csv   (script 25)
# Out: Reviewer_Comments/Figures/Fig5F_Exhaustion_vs_viral_load.png  (+ _source_data.csv)
#      Reviewer_Comments/Figures/FigS11D_Stemness_vs_viral_load.png  (+ _source_data.csv)
#
# CD8_BASE sets the repository root; CD8_REV_TABLES and CD8_REV_FIGS redirect
# the input table folder and the output figure folder.
################################################################################
suppressPackageStartupMessages({library(ggplot2); library(cowplot); library(ggrepel)})
R <- local({
  b <- Sys.getenv("CD8_BASE"); if (nzchar(b)) return(normalizePath(b))
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  f <- if (length(f)) gsub("~\\+~", " ", f[1]) else tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
  d <- if (length(f) && nzchar(f)) dirname(normalizePath(f)) else getwd()
  while (!dir.exists(file.path(d, "Reviewer_Comments")) && dirname(d) != d) d <- dirname(d)
  if (!dir.exists(file.path(d, "Reviewer_Comments"))) stop("set CD8_BASE to the repository root", call. = FALSE)
  d
})
TAB <- Sys.getenv("CD8_REV_TABLES", file.path(R, "Reviewer_Comments", "Tables"))
FIG <- Sys.getenv("CD8_REV_FIGS",   file.path(R, "Reviewer_Comments", "Figures"))
dir.create(FIG, recursive = TRUE, showWarnings = FALSE)

art_colors <- c("Pre-ART" = "#4A90D9", "Suppressed" = "#52B788", "Unsuppressed" = "#E76F51")
s <- read.csv(file.path(TAB, "Table3_per_sample_module_scores.csv"))
s$log10_VL <- log10(s$viral_load + 1)
s$group <- factor(s$group, levels = names(art_colors))

panel <- function(y, ylab, title, stub, font, size_legend, w, h) {
  ct <- cor.test(s$log10_VL, s[[y]], method = "spearman", exact = FALSE)
  p <- ggplot(s, aes(x = log10_VL, y = .data[[y]])) +
    geom_point(aes(color = group, size = n_expanded_effector_cells), alpha = 0.8) +
    geom_smooth(method = "lm", formula = y ~ x, se = TRUE, color = "grey30", linewidth = 0.8, linetype = "dashed") +
    geom_text_repel(aes(label = participant), size = 4, max.overlaps = 15, color = "grey30", seed = 1) +
    scale_color_manual(values = art_colors, name = "ART Status") +
    scale_size_continuous(range = c(3, 9), name = "N expanding\ncells") +
    annotate("text", x = -Inf, y = Inf,
             label = sprintf("\u03c1 = %.2f\np = %.2g", ct$estimate, ct$p.value),
             hjust = -0.1, vjust = 1.3, size = 7, fontface = "bold") +
    labs(x = expression(log[10]~viral~load), y = ylab, title = title) +
    theme_cowplot(font_size = font) +
    theme(axis.text = element_text(size = font - 4), axis.title = element_text(size = font - 2),
          plot.title = element_text(size = font, face = "bold"), legend.position = "bottom",
          legend.box = "vertical", legend.box.just = "left", legend.title = element_text(face = "bold"),
          plot.background = element_rect(fill = "white", color = NA)) +
    guides(color = guide_legend(order = 1, override.aes = list(size = 5)),
           size = if (size_legend) guide_legend(order = 2) else "none")
  ggsave(file.path(FIG, paste0(stub, ".png")), plot = p, width = w, height = h, dpi = 300, bg = "white")
  write.csv(s[, c("sample", "participant", "group", "viral_load", "log10_VL", "n_expanded_effector_cells", y)],
            file.path(FIG, paste0(stub, "_source_data.csv")), row.names = FALSE)
  cat(sprintf("%s: rho = %.3f, p = %.3g, n = %d samples\n", stub, ct$estimate, ct$p.value, nrow(s)))
}
panel("mean_Exhaustion", "Mean exhaustion score", "Exhaustion vs viral load",
      "Fig5F_Exhaustion_vs_viral_load", 18, TRUE, 8, 8)
panel("mean_Stemness", "Mean stemness score", "Stemness vs viral load",
      "FigS11D_Stemness_vs_viral_load", 20, FALSE, 9, 8)
