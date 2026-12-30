#!/usr/bin/env python3
"""
Build the Source Data workbook and the figure folders in manuscript order.

The figure scripts write each panel under the working name it had when the
script was written (Manuscript/Figure N, Manuscript/Supplementary N,
Reviewer_Comments/Figures). This script is the one place that maps those
outputs to the panel letters of the revised manuscript (Figures 1-5,
Supplementary Figures S1-S11). For every panel it writes
  - a sheet of TARA_SourceData.xlsx,
  - the same table(s) as CSV in Manuscript/Figures/<figure>/source_data/,
  - a copy of the panel image in Manuscript/Figures/<figure>/,
and it writes Manuscript/Figures/README.md, which lists each panel with its
files and the script that draws it. Nothing is recomputed here except the
counts of differentially expressed genes of Supplementary Figure S1C-D, which
are counted from the saved MAST results.

In : Manuscript/<figure>/source_data/*.csv                      (Scripts/3. Manuscript)
     Reviewer_Comments/Figures/*_source_data.csv                (Scripts/4. Revision, CP018 - FACTseq)
     Reviewer_Comments/Tables/*.csv                             (Scripts/4. Revision)
     Analysis/Differential_Expression/<contrast>/*.csv          (Scripts/2. Analysis)
     Analysis/Participant_Level/cell_metadata_PBMC.csv.gz       (script 24)
     panel images written by the scripts named in SCRIPT below
Out: Manuscript/TARA_SourceData.xlsx
     Manuscript/Figures/<figure>/<panel>_<name>.png, source_data/<panel>.csv, README.md
     Reviewer_Comments/Tables/Source_Data_panel_index.csv       (panel, sheet, rows, source files)

CD8_BASE sets the repository root, CD8_REV_META the folder with the script 24
exports, CD8_REV_TABLES the folder the index is written to, CD8_SOURCE_DATA_OUT
the path of the workbook and CD8_FIGURES_OUT the folder of the figure folders
(rebuilt from scratch on every run).
"""
import os
import pathlib
import re
import shutil
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import numpy as np
import pandas as pd
from openpyxl import Workbook
from openpyxl.cell import WriteOnlyCell
from openpyxl.styles import Font
from config_participant_level import REPO, META, TAB

OUT = pathlib.Path(os.environ.get("CD8_SOURCE_DATA_OUT") or REPO / "Manuscript" / "TARA_SourceData.xlsx")
FIGS = pathlib.Path(os.environ.get("CD8_FIGURES_OUT") or REPO / "Manuscript" / "Figures")
MAN, RFIG, RTAB, DE = REPO / "Manuscript", REPO / "Reviewer_Comments" / "Figures", REPO / "Reviewer_Comments" / "Tables", REPO / "Analysis" / "Differential_Expression"
PIDS = ["CP003", "CP006", "CP013", "CP018", "CP020"]
used = []                                                    # source files read for the panel being built


def rd(path, **kw):
    used.append(str(pathlib.Path(path).relative_to(REPO)) if str(path).startswith(str(REPO)) else pathlib.Path(path).name)
    return pd.read_csv(path, low_memory=False, **kw)


def sd(figure, stub):                                        # a panel table written by a manuscript figure script
    return rd(MAN / figure / "source_data" / f"{stub}_source_data.csv")


def rf(stub):                                                # a panel table written by a revision script
    return rd(RFIG / f"{stub}_source_data.csv")


def flat(df):                                                # line breaks in plot labels -> spaces
    df = df.rename(columns=lambda c: re.sub(r"\s+", " ", str(c)).strip())
    for c in df.columns:
        if df[c].dtype == object:
            df[c] = df[c].map(lambda v: re.sub(r"\s*\n\s*", " ", v) if isinstance(v, str) else v)
    return df


def volcano(figure, stub):
    d = sd(figure, stub)
    return d[[c for c in ["gene", "avg_log2FC", "p_val", "p_val_adj", "pct.1", "pct.2", "highlight", "label"] if c in d.columns]].rename(
        columns={"highlight": "functional_category", "label": "labelled_on_panel"})


def de_counts(folder, suffix):
    rows = []
    for f in sorted((DE / folder).glob("*.csv")):
        d = rd(f)
        rows.append({"cluster": f.name.replace(suffix, "").replace("_", " "), "n_DE_genes_padj_lt_0.05": int((d.p_val_adj < 0.05).sum()), "n_genes_tested": len(d)})
    return pd.DataFrame(rows).sort_values("n_DE_genes_padj_lt_0.05", ascending=False)


def per_sample(score, label):                                # Figure 5F and S11D: script 25 values (Table S1 viral loads)
    d = rd(RTAB / "Table3_per_sample_module_scores.csv")
    d["log10_viral_load_plus_1"] = np.log10(d["viral_load"] + 1)
    keep = ["sample", "participant", "group", "viral_load", "log10_viral_load_plus_1", "n_expanded_effector_cells", score]
    return d[keep].rename(columns={"viral_load": "viral_load_copies_per_mL", score: label})


# ---- panel builders ------------------------------------------------------------
def fig1b():
    # each feature plot is drawn in its own cell order (highest expression last), so align the four by coordinate
    p = [sd("Figure 1", f"Fig1B_CD3_CD8_FeaturePlots_panel{i}_data") for i in (1, 2, 3, 4)]
    p = [q.sort_values(list(q.columns[:2]), kind="mergesort").reset_index(drop=True) for q in p]
    assert not p[0].duplicated(list(p[0].columns[:2])).any(), "Figure 1B: two cells share coordinates"
    for q in p[1:]:
        assert np.allclose(q.iloc[:, :2].values, p[0].iloc[:, :2].values), "Figure 1B panels are not in the same cell order"
    out = p[0].iloc[:, :3].copy(); out.columns = ["UMAP1", "UMAP2", "cluster"]
    for q, lab in zip(p, ["RNA_", "RNA_", "protein_", "protein_"]):
        out[lab + q.columns[3]] = q.iloc[:, 3].values
    return out


def fig1c():
    return pd.concat([sd("Figure 1", f"Fig1D_CD8_Cluster_UMAP_colored_layer{i}") for i in (1, 2)], ignore_index=True)


def fig1de(modality):
    d = rd(RTAB / "R2M1b_03_Fig1C_bubble_source.csv")
    d = d[d.modality.str.contains(modality)]
    assert len(d), modality
    return d.rename(columns={"pct.exp": "pct_cells_expressing", "avg.exp": "mean_expression", "avg.exp.scaled": "mean_expression_scaled", "module": "marker_group"})


def fig2a_umap():
    out = []
    for i, cond in ((1, "HEI"), (2, "HEU"), (3, "HUU")):
        for layer in (1, 2):
            d = sd("Figure 2", f"Fig2A_i_ClonalExpansion_UMAP_panel{i}_layer{layer}")
            out.append(pd.DataFrame({"condition": cond, "UMAP1": d.UMAP1, "UMAP2": d.UMAP2, "clone_size_category": d.cloneSize_plot}))
    return pd.concat(out, ignore_index=True)


def fig2b_alluvial():
    out = []
    for p in PIDS:
        d = sd("Figure 2", f"Fig2B_Alluvial_{p}"); d.insert(0, "participant", p); out.append(d)
    return pd.concat(out, ignore_index=True).rename(columns={"clones": "clone_label", "Count": "cells", "original.clones": "clonotype"})


def fig2b_clinical():
    out = pd.concat([sd("Figure 2", f"Fig2B_{k}_{p}") for p in PIDS for k in ("VL", "CD4")], ignore_index=True)
    return out.drop_duplicates().sort_values(["PID", "Age_months"]).rename(columns={"VL": "viral_load_copies_per_mL", "VL_log": "log10_viral_load", "CD4_mm3": "CD4_cells_per_mm3", "CD4_pct": "CD4_percent"})


def fig2c():
    out = []
    for p in PIDS:
        d = sd("Figure 2", f"Fig2C_Waffle_{p}"); d = d[d.category != "_empty"]
        out.append(d.groupby("category").size().rename("n_expanded_clonotypes").reset_index().assign(participant=p))
    d = pd.concat(out, ignore_index=True).pivot(index="participant", columns="category", values="n_expanded_clonotypes").fillna(0).astype(int)
    d = d[[c for c in ["HIV", "CMV", "EBV", "Influenza", "TB", "Other", "Unknown"] if c in d.columns]]
    d["total_expanded_clonotypes"] = d.sum(axis=1)
    return d.reset_index().rename(columns={c: f"n_{c}" for c in ["HIV", "CMV", "EBV", "Influenza", "TB", "Other", "Unknown"]})


def fig4abc():
    a, b, c = (sd("Figure 4", n).sort_values(["UMAP1", "UMAP2"], kind="mergesort").reset_index(drop=True)
               for n in ("Fig4A_UMAP_CD8_subclusters", "Fig4C_UMAP_ART_status", "Fig4B_UMAP_cloneSize"))
    assert not a.duplicated(["UMAP1", "UMAP2"]).any(), "Figure 4A: two cells share coordinates"
    assert np.allclose(a[["UMAP1", "UMAP2"]].values, b[["UMAP1", "UMAP2"]].values) and np.allclose(a[["UMAP1", "UMAP2"]].values, c[["UMAP1", "UMAP2"]].values)
    return pd.DataFrame({"UMAP1": a.UMAP1, "UMAP2": a.UMAP2, "panel_A_cluster": a.Cluster, "panel_B_ART_status": b.ART_Status, "panel_C_clone_size_category": c.cloneSize})


def fig5a():
    cells = sd("Figure 5", "Fig5A_alt_FateArrows_pseudotime_UMAP").rename(columns={"state": "cluster", "pt": "monocle3_pseudotime"})
    arrows = sd("Figure 5", "Fig5A_alt_FateArrows_pseudotime_UMAP_layer2").rename(columns={"state": "cluster", ".pt": "median_pseudotime", "n": "n_cells", "fate": "arrow_points_to"})
    return cells, arrows.drop(columns=[c for c in ["k"] if c in arrows.columns])


def fig5de():
    return sd("Figure 5", "Fig5C_Exhaustion_pseudotime").rename(columns={"Timepoint": "ART_status", "Exhaustion": "panel_D_exhaustion_score", "TypeI_IFN_Memory": "panel_E_type_I_IFN_associated_score"})


def s1b():
    d = rd(META / "cell_metadata_PBMC.csv.gz")
    return d[["UMAP1", "UMAP2", "Annotation", "orig.ident", "Condition"]].rename(columns={"Annotation": "cluster", "orig.ident": "sample", "Condition": "exposure_group"})


def s1e():
    genes = "GBP5 IFITM3 STAT1 BST2 IFI44L IFIT3 LY6E OAS1 IFI44 MX1 IFI6 XAF1 OAS2 RSAD2 IRF7 OAS3 IFITM1 IFI27 MX2 IFIT1".split()
    rows = []
    for folder, suffix, lab in (("HEIvsHEU_PreART", "_HEI_vs_HEU.csv", "HEI vs HEU"), ("HEUvsHUU", "_HEU_vs_HUU.csv", "HEU vs HUU")):
        for cl, short in (("Naive_1_CD4", "CD4"), ("Naive_1_CD8", "CD8")):
            d = rd(DE / folder / f"{cl}{suffix}", index_col=0)
            for g in genes:
                r = d.loc[g] if g in d.index else None
                rows.append({"comparison": lab, "column_on_panel": short, "cluster": cl.replace("_", " "), "gene": g,
                             "avg_log2FC": None if r is None else r.avg_log2FC, "p_val_adj": None if r is None else r.p_val_adj,
                             "tested": r is not None})
    return pd.DataFrame(rows)


def s3a():
    d = sd("Supplementary 2", "S2A_CloneSizeDistribution_panel1_data")
    keep = [c for c in ["orig.ident", "Condition", "Annotation", "clonalFrequency", "cloneSize"] if c in d.columns]
    return d[keep], sd("Supplementary 2", "S2A_CloneSizeDistribution_panel2_data")


def s7b():
    d = sd("Supplementary 9", "S9B_KIR_clonal_expansion")
    return d[[c for c in ["orig.ident", "PID", "Timepoint_Group", "CD8_Annotation", "clonalFrequency", "cloneSize"] if c in d.columns]]


def s5c_f(stub):
    stats = rd(RTAB / "Fig3supp_module_score_statistics_both_donors.csv")
    return rf(stub), stats


def s11abc():
    return sd("Supplementary 8", "S8_Row1_pseudotime_modules_panel1_data").rename(columns={"Timepoint": "ART_status", "Cytotoxicity": "panel_A_cytotoxicity_score", "Inflammatory_Chemokines": "panel_B_inflammatory_chemokines_score", "Stemness": "panel_C_stemness_score"})


# (sheet, panel as cited, what the sheet holds, builder returning one table or a tuple of tables)
PANELS = [
    ("Fig1A", "Figure 1A", "WNN UMAP coordinates and broad lineage of each entry-visit cell (n = 79,705)", lambda: sd("Figure 1", "Fig1A_Total_UMAP_colored")),
    ("Fig1B", "Figure 1B", "CD3E and CD8A RNA and CD3 and CD8A surface protein of each entry-visit cell", fig1b),
    ("Fig1C", "Figure 1C", "WNN UMAP coordinates with the six CD8 clusters; other cells are 'Other'", fig1c),
    ("Fig1D", "Figure 1D", "Surface protein dot plot of the six CD8 clusters: percentage of cells expressing and scaled mean", lambda: fig1de("protein")),
    ("Fig1E", "Figure 1E", "Transcript dot plot of the six CD8 clusters: percentage of cells expressing and scaled mean", lambda: fig1de("ranscript|RNA")),
    ("Fig1F", "Figure 1F", "TEMRA/CTL CD8 cells as a percentage of PBMC, one row per infant", lambda: sd("Figure 1", "Fig1E_TEMRA_Proportion")),
    ("Fig1G", "Figure 1G", "Tex CD8 cells as a percentage of PBMC and plasma viral load at entry, one row per HEI infant", lambda: sd("Figure 1", "Fig1F_Tex_VL_Correlation")),
    ("Fig2A_left", "Figure 2A, left", "WNN UMAP coordinates and clone-size category of each cell, by exposure group (n = 126,435)", fig2a_umap),
    ("Fig2A_right", "Figure 2A, right", "Cells per clone-size category in each CD8 cluster", lambda: sd("Figure 2", "Fig2A_ii_ClonalOccupy_CD8clusters")),
    ("Fig2B_alluvial", "Figure 2B, top", "Cells of the top 20 expanded clonotypes at each timepoint, per participant", fig2b_alluvial),
    ("Fig2B_clinical", "Figure 2B, bottom", "Plasma viral load and CD4 count by age, per participant", fig2b_clinical),
    ("Fig2C", "Figure 2C", "Expanded clonotypes per predicted antigen category (one square each on the panel), per participant", fig2c),
    ("Fig3B", "Figure 3B", "UMAP coordinates, cluster, participant and HIV-responsive status of each stimulated cell (n = 8,359)", lambda: rf("Fig3B_UMAP")),
    ("Fig3C", "Figure 3C", "HIV-responsive clonotypes by number of timepoints detected, per participant", lambda: rf("Fig3E_persistence_both_donors")),
    ("Fig3D", "Figure 3D", "Cells per HIV-responsive clonotype at each timepoint (clonotypes detected at two or more timepoints)", lambda: rf("Fig3C_alluvial_both_donors")),
    ("Fig3E", "Figure 3E", "Percentage of matched ex vivo cells expressing each functional gene, per participant", lambda: rf("Fig3D_functional_profile_both_donors")),
    ("Fig3F", "Figure 3F", "Cluster distribution of matched ex vivo cells, per participant", lambda: rf("Fig3F_TARA_clusters_both_donors")),
    ("Fig4A-C", "Figure 4A-C", "WNN UMAP coordinates of each HEI CD8 cell (n = 18,843) with sub-cluster, ART status and clone-size category", fig4abc),
    ("Fig4D", "Figure 4D", "Percentage of clonally expanded cells among effector clusters, one row per sample", lambda: sd("Figure 4", "Fig4D_PctExpanding_perSample")),
    ("Fig4E", "Figure 4E", "MAST results, expanded cells of suppressed vs unsuppressed samples, all effector clusters", lambda: volcano("Figure 4", "Fig4E_Volcano_AllClusters")),
    ("Fig4F", "Figure 4F", "Cohen's d and BH-adjusted p value per module, effector cluster and comparison", lambda: sd("Figure 4", "Fig4F_CohenD_AllComparisons_all").drop(columns=["star_x", "star_hjust"], errors="ignore")),
    ("Fig5A", "Figure 5A", "Monocle3 pseudotime of each cell on the WNN UMAP; second table: cluster positions that anchor the arrows", fig5a),
    ("Fig5B", "Figure 5B", "Cells of each naive-branch population by ART status; second table: Fisher enrichment tests",
     lambda: (sd("Figure 5", "Fig5F_Naive_branch_composition").drop(columns=["pct_label"], errors="ignore"), rd(MAN / "Figure 5" / "Fig5F_enrichment_fisher_tests.csv"))),
    ("Fig5C", "Figure 5C", "Monocle3 pseudotime of each cell with ART status", lambda: sd("Figure 5", "Fig5B_Pseudotime_density")),
    ("Fig5D-E", "Figure 5D-E", "Exhaustion and type I IFN-associated module scores of each expanded effector cell along pseudotime", fig5de),
    ("Fig5F", "Figure 5F", "Per-sample mean exhaustion score of expanded effector cells and plasma viral load (Supplementary Table S1 values)", lambda: per_sample("mean_Exhaustion", "mean_exhaustion_score")),
    ("FigS1A", "Supplementary Figure S1A", "Surface protein dot plot across broad PBMC lineages", lambda: sd("Supplementary 1", "S1A_PBMC_Lineage_DotPlot")),
    ("FigS1B", "Supplementary Figure S1B", "WNN UMAP coordinates and cluster of every cell (n = 126,435)", s1b),
    ("FigS1C", "Supplementary Figure S1C", "Genes with adjusted p < 0.05 per cluster, HEI vs HEU before ART (MAST)", lambda: de_counts("HEIvsHEU_PreART", "_HEI_vs_HEU.csv")),
    ("FigS1D", "Supplementary Figure S1D", "Genes with adjusted p < 0.05 per cluster, HEU vs HUU at entry (MAST)", lambda: de_counts("HEUvsHUU", "_HEU_vs_HUU.csv")),
    ("FigS1E", "Supplementary Figure S1E", "MAST log2 fold change and adjusted p of the interferon-stimulated genes shown (Naive 1 CD4 and Naive 1 CD8)", s1e),
    ("FigS2A", "Supplementary Figure S2A", "Transcript dot plot of the CD8 clusters with other PBMC lineages as reference rows", lambda: rf("R2M1b_05_bubble_RNA_PBMCscale")),
    ("FigS2B", "Supplementary Figure S2B", "Percentage of cells expressing each surface protein in Naive 1 and Naive 2 CD8 (top 20 by difference)", lambda: sd("Supplementary 1", "S1C_Naive1_vs_Naive2_ADT")),
    ("FigS2C", "Supplementary Figure S2C", "CD45RO, CD45RA and CD95 (FAS) protein of each cell in the sub-gated parent cluster, with gate", lambda: sd("Supplementary 1", "S1B_CD8_SubGating_panel1_data")),
    ("FigS2D", "Supplementary Figure S2D", "Frequency of each CD8 cluster as a percentage of CD8 T cells and of PBMC, one row per infant and cluster", lambda: rf("Fig1F_S2D_cluster_frequency_CD8_denominator")),
    ("FigS2E", "Supplementary Figure S2E", "Frequency of each CD8 cluster and plasma viral load at entry, one row per HEI infant and cluster", lambda: rf("Fig1G_S2E_VL_correlation_CD8_denominator")),
    ("FigS3A", "Supplementary Figure S3A", "Clonal frequency of each TCR-bearing CD8 cell (left); expanded cells per exposure group (right, second table)", s3a),
    ("FigS3B", "Supplementary Figure S3B", "Cells in expanded clonotypes as a percentage of TCR-recovered CD8 cells, one row per sample", lambda: rd(RTAB / "R2M2b_01_clonotype_frequency_by_timepoint.csv")),
    ("FigS4A", "Supplementary Figure S4A", "Expanded clonotypes detected at one or at two or more timepoints, per participant", lambda: sd("Supplementary 2", "S2B_ClonalPersistence")),
    ("FigS4B", "Supplementary Figure S4B", "Number of CD8 clusters occupied by each expanded clonotype (n = 821)", lambda: sd("Supplementary 2", "S2C_CrossCluster_ClonalSharing_panel1_data")),
    ("FigS4C", "Supplementary Figure S4C", "Expanded clonotypes shared between each pair of CD8 clusters", lambda: sd("Supplementary 2", "S2C_CrossCluster_ClonalSharing_panel2_data")),
    ("FigS4D", "Supplementary Figure S4D", "Expanded clonotypes per predicted antigen category at each timepoint, per participant", lambda: sd("Supplementary 2", "S2D_Temporal_EpitopeSpecificity")),
    ("FigS5A", "Supplementary Figure S5A", "Marker gene dot plot across the six stimulated CD8 populations", lambda: rf("Fig3supp_C_dot_plot_both_donors")),
    ("FigS5B", "Supplementary Figure S5B", "Cell cycle phase by population, per participant", lambda: rf("Fig3supp_A_cell_cycle_both_donors")),
    ("FigS5C", "Supplementary Figure S5C", "Module scores of HIV-responsive and other cells: n and median per participant; second table: tests", lambda: s5c_f("Fig3supp_B_module_scores_HIVvsOther_both_donors")),
    ("FigS5D", "Supplementary Figure S5D", "HIV-responsive cells per population, per participant", lambda: rf("Fig3supp_D_HIV_responsive_by_cluster_both_donors")),
    ("FigS5E", "Supplementary Figure S5E", "Timepoint composition of each population, per participant", lambda: rf("Fig3supp_E_timepoint_composition_both_donors")),
    ("FigS5F", "Supplementary Figure S5F", "Module scores of HIV-responsive cells at the early and late timepoint: n and median; second table: tests", lambda: s5c_f("Fig3supp_F_module_scores_2m_vs_late_both_donors")),
    ("FigS6A", "Supplementary Figure S6A", "Mean surface protein expression per CD8 sub-cluster, row-normalised to 0-1", lambda: sd("Supplementary 4", "heatmap_adt_mat")),
    ("FigS6B", "Supplementary Figure S6B", "Mean RNA expression per CD8 sub-cluster, row-normalised to 0-1", lambda: sd("Supplementary 4", "heatmap_rna_mat")),
    ("FigS6C", "Supplementary Figure S6C", "CD45RO and CD95 (FAS) protein of each cell in the naive source clusters, with gate", lambda: sd("Supplementary 4", "S4C_ADT_gating")),
    ("FigS7A", "Supplementary Figure S7A", "KIR+ innate-like CD8 cells by ART status", lambda: sd("Supplementary 9", "S9A_KIR_proportion")),
    ("FigS7B", "Supplementary Figure S7B", "Clonal frequency of each KIR+ innate-like CD8 cell with ART status", s7b),
    ("FigS7C", "Supplementary Figure S7C", "MAST results, KIR+ innate-like CD8 cells of suppressed vs unsuppressed samples", lambda: volcano("Supplementary 9", "S9C_KIR_volcano")),
    ("FigS7D", "Supplementary Figure S7D", "Cells of the top KIR+ clonotypes in each CD8 sub-cluster", lambda: sd("Supplementary 9", "S9D_KIR_shared_clonotypes")),
    ("FigS8A", "Supplementary Figure S8A", "MAST results, expanded cells of suppressed vs unsuppressed samples, TEM CD8", lambda: volcano("Supplementary 6", "S6A_Volcano_TEM_CD8")),
    ("FigS8B", "Supplementary Figure S8B", "MAST results, expanded cells of suppressed vs unsuppressed samples, TEMRA CD8", lambda: volcano("Supplementary 6", "S6B_Volcano_TEMRA_CD8")),
    ("FigS8C", "Supplementary Figure S8C", "MAST results, expanded cells of suppressed vs unsuppressed samples, CD16+ Effector CD8", lambda: volcano("Supplementary 6", "S6C_Volcano_CD16__Effector_CD8")),
    ("FigS9A", "Supplementary Figure S9A", "Share of each CD8 sub-cluster from each ART condition (rows sum to 1)", lambda: sd("Supplementary 5", "heatmap_comp_mat")),
    ("FigS9B", "Supplementary Figure S9B", "Share of each ART condition's cells in each CD8 sub-cluster (columns sum to 1)", lambda: sd("Supplementary 5", "heatmap_comp_col")),
    ("FigS9C", "Supplementary Figure S9C", "Share of each CD8 sub-cluster by ART status, averaged across participants", lambda: rd(RTAB / "RevFig_S_CD8_composition_alluvial.csv")),
] + [
    (f"FigS10{l}", f"Supplementary Figure S10{l}", f"MAST results, {c}", (lambda l=l: volcano("Supplementary 7", f"S7_{l}_Volcano")))
    for l, c in zip("ABCDEF", ["Naive CD8 vs Naive CD8 2", "Naive CD8 vs Naive CD8 3", "Naive CD8 vs Naive CD8 4", "Naive CD8 2 vs Naive CD8 3", "Naive CD8 2 vs Naive CD8 4", "Naive CD8 3 vs Naive CD8 4"])
] + [
    ("FigS11A-C", "Supplementary Figure S11A-C", "Cytotoxicity, inflammatory-chemokine and stemness module scores of each expanded effector cell along pseudotime", s11abc),
    ("FigS11D", "Supplementary Figure S11D", "Per-sample mean stemness score of expanded effector cells and plasma viral load (Supplementary Table S1 values)", lambda: per_sample("mean_Stemness", "mean_stemness_score")),
]
NO_DATA = [("Figure 3A", "Experimental design and representative sort gates; no plotted numerical data")]

M3, RV, FS, AN = "Scripts/3. Manuscript/", "Scripts/4. Revision/", "Scripts/CP018 - FACTseq/", "Scripts/2. Analysis/"
# script that draws each panel (the first one listed writes the image copied below)
SCRIPT = {
    **{k: M3 + "Figure_1.R" for k in ("Fig1A", "Fig1B", "Fig1C", "Fig1F", "Fig1G", "FigS1A", "FigS2B")},
    "Fig1D": RV + "16.Deferred_Manuscript_Panels.R", "Fig1E": RV + "16.Deferred_Manuscript_Panels.R",
    **{k: M3 + "Figure_2.R" for k in ("Fig2A_left", "Fig2A_right", "Fig2B_alluvial", "Fig2B_clinical", "Fig2C", "FigS3A", "FigS4A", "FigS4D")},
    "Fig3B": FS + "14.Joint_UMAPs_Annotated.R",
    **{k: FS + "17.Figure3_Both_Donors.R" for k in ("Fig3C", "Fig3D", "Fig3E", "Fig3F", "FigS5A", "FigS5B", "FigS5C", "FigS5D", "FigS5E", "FigS5F")},
    **{k: M3 + "Figure_4.R" for k in ("Fig4A-C", "Fig4D", "Fig4E", "Fig4F")},
    "Fig5A": M3 + "Figure_5b_Trajectory_FateArrows.R",
    **{k: M3 + "Figure_5.R" for k in ("Fig5B", "Fig5C", "Fig5D-E")},
    "Fig5F": RV + "30.Viral_Load_Panels_Table_S1_Values.R", "FigS11D": RV + "30.Viral_Load_Panels_Table_S1_Values.R",
    "FigS1B": AN + "2. WNN_Annotation.R", "FigS1C": AN + "2. WNN_Annotation.R", "FigS1D": AN + "2. WNN_Annotation.R",
    "FigS1E": AN + "2. WNN_Annotation.R (MAST results; the panel itself is not drawn by a repository script)",
    "FigS2A": RV + "17.Lineage_Markers_PBMC_Scale.R",
    "FigS2C": RV + "22.Subgating_UMAP_and_Source_Cluster.R; " + M3 + "Figure_1.R",
    "FigS2D": RV + "19.Cluster_Frequency_CD8_Denominator.R", "FigS2E": RV + "19.Cluster_Frequency_CD8_Denominator.R",
    "FigS3B": RV + "13.Clonotype_Frequencies.R",
    "FigS4B": RV + "21.Naive_Comparisons_and_Clone_Sharing.R; " + M3 + "Figure_2.R",
    "FigS4C": RV + "21.Naive_Comparisons_and_Clone_Sharing.R; " + M3 + "Figure_2.R",
    "FigS9C": RV + "11.Composition_Panels.R",
    **{k: M3 + "Supliment_4_9.R" for k in ["FigS6A", "FigS6B", "FigS6C", "FigS7A", "FigS7B", "FigS7C", "FigS7D", "FigS8A", "FigS8B", "FigS8C", "FigS9A", "FigS9B", "FigS11A-C"] + [f"FigS10{l}" for l in "ABCDEF"]},
}
MF, RF_, DEF = "Manuscript/", "Reviewer_Comments/Figures/", "Analysis/Differential_Expression/"
# panel image(s): (file written by the script, name in the manuscript-ordered folder)
IMAGES = {
    "Fig1A": [(MF + "Figure 1/Fig1A_Total_UMAP_colored.png", "Fig1A_Total_UMAP.png")],
    "Fig1B": [(MF + "Figure 1/Fig1B_CD3_CD8_FeaturePlots.png", "Fig1B_CD3_CD8_FeaturePlots.png")],
    "Fig1C": [(MF + "Figure 1/Fig1D_CD8_Cluster_UMAP_colored.png", "Fig1C_CD8_Cluster_UMAP.png")],
    "Fig1D": [(RF_ + "R2M1b_03_Fig1C_bubble_ADT.png", "Fig1D_Surface_Protein_DotPlot.png")],
    "Fig1E": [(RF_ + "R2M1b_04_Fig1C_bubble_RNA.png", "Fig1E_Transcript_DotPlot.png")],
    "Fig1F": [(MF + "Figure 1/Fig1E_TEMRA_Proportion.png", "Fig1F_TEMRA_Proportion.png")],
    "Fig1G": [(MF + "Figure 1/Fig1F_Tex_VL_Correlation.png", "Fig1G_Tex_VL_Correlation.png")],
    "Fig2A_left": [(MF + "Figure 2/Fig2A_i_ClonalExpansion_UMAP.png", "Fig2A_left_ClonalExpansion_UMAP.png")],
    "Fig2A_right": [(MF + "Figure 2/Fig2A_ii_ClonalOccupy_CD8clusters.png", "Fig2A_right_ClonalOccupy_CD8clusters.png")],
    "Fig2B_alluvial": [(MF + f"Figure 2/Fig2B_Alluvial_{p}.png", f"Fig2B_Alluvial_{p}.png") for p in PIDS],
    "Fig2B_clinical": [(MF + f"Figure 2/Fig2B_Clinical_{p}.png", f"Fig2B_Clinical_{p}.png") for p in PIDS],
    "Fig2C": [(MF + "Figure 2/Fig2C_Waffle_Combined.png", "Fig2C_Waffle.png"), (MF + "Figure 2/Fig2C_Waffle_Legend.png", "Fig2C_Waffle_Legend.png")],
    "Fig3B": [(RF_ + "Fig3B_UMAP_annotated.png", "Fig3B_UMAP_Annotated.png"), (RF_ + "Fig3B_UMAP_HIV_responsive.png", "Fig3B_UMAP_HIV_Responsive.png")],
    "Fig3C": [(RF_ + "Fig3E_persistence_both_donors.png", "Fig3C_Timepoints_Detected.png")],
    "Fig3D": [(RF_ + "Fig3C_alluvial_both_donors.png", "Fig3D_Alluvial.png")],
    "Fig3E": [(RF_ + "Fig3D_functional_profile_both_donors.png", "Fig3E_Functional_Profile.png")],
    "Fig3F": [(RF_ + "Fig3F_TARA_clusters_both_donors.png", "Fig3F_ExVivo_Clusters.png")],
    "Fig4A-C": [(MF + "Figure 4/Fig4A_UMAP_CD8_subclusters.png", "Fig4A_UMAP_CD8_subclusters.png"), (MF + "Figure 4/Fig4C_UMAP_ART_status.png", "Fig4B_UMAP_ART_status.png"),
                (MF + "Figure 4/Fig4B_UMAP_cloneSize.png", "Fig4C_UMAP_cloneSize.png")],
    "Fig4D": [(MF + "Figure 4/Fig4D_PctExpanding_perSample.png", "Fig4D_PctExpanding_perSample.png")],
    "Fig4E": [(MF + "Figure 4/Fig4E_Volcano_AllClusters.png", "Fig4E_Volcano_AllClusters.png")],
    "Fig4F": [(MF + "Figure 4/Fig4F_CohenD_AllComparisons_all.png", "Fig4F_CohenD_AllComparisons.png")],
    "Fig5A": [(MF + "Figure 5/Fig5A_alt_FateArrows_pseudotime_UMAP.png", "Fig5A_Pseudotime_UMAP.png")],
    "Fig5B": [(MF + "Figure 5/Fig5F_Naive_branch_composition.png", "Fig5B_Naive_branch_composition.png")],
    "Fig5C": [(MF + "Figure 5/Fig5B_Pseudotime_density.png", "Fig5C_Pseudotime_density.png")],
    "Fig5D-E": [(MF + "Figure 5/Fig5C_Exhaustion_pseudotime.png", "Fig5D_Exhaustion_pseudotime.png"), (MF + "Figure 5/Fig5D_IFN_memory_pseudotime.png", "Fig5E_TypeI_IFN_pseudotime.png")],
    "Fig5F": [(RF_ + "Fig5F_Exhaustion_vs_viral_load.png", "Fig5F_Exhaustion_vs_viral_load.png")],
    "FigS1A": [(MF + "Supplementary 1/S1A_PBMC_Lineage_DotPlot.png", "FigS1A_PBMC_Lineage_DotPlot.png")],
    "FigS1B": [("Analysis/Annotation/Cluster_Plot/TARA_Detailed_UMAP.png", "FigS1B_All_Cluster_UMAP.png")],
    "FigS1C": [(DEF + "HEIvsHEU_PreART/Summary_DE_Counts_HEI_vs_HEU.png", "FigS1C_DE_Counts_HEI_vs_HEU.png")],
    "FigS1D": [(DEF + "HEUvsHUU/Summary_DE_Counts_HEU_vs_HUU.png", "FigS1D_DE_Counts_HEU_vs_HUU.png")],
    "FigS1E": [],
    "FigS2A": [(RF_ + "R2M1b_05_bubble_RNA_PBMCscale.png", "FigS2A_Transcript_DotPlot_PBMC_scale.png")],
    "FigS2B": [(MF + "Supplementary 1/S1C_Naive1_vs_Naive2_ADT.png", "FigS2B_Naive1_vs_Naive2_ADT.png")],
    "FigS2C": [(RF_ + "FigS1B_subgating.png", "FigS2C_CD8_SubGating.png")],
    "FigS2D": [(RF_ + "Fig1F_S2D_cluster_frequency_CD8_denominator.png", "FigS2D_Cluster_Frequency_CD8_denominator.png")],
    "FigS2E": [(RF_ + "Fig1G_S2E_VL_correlation_CD8_denominator.png", "FigS2E_VL_Correlation_CD8_denominator.png")],
    "FigS3A": [(MF + "Supplementary 2/S2A_CloneSizeDistribution.png", "FigS3A_CloneSizeDistribution.png")],
    "FigS3B": [(RF_ + "R2M2b_02_clonotype_frequency.png", "FigS3B_Expanded_Cell_Frequency.png")],
    "FigS4A": [(MF + "Supplementary 2/S2B_ClonalPersistence.png", "FigS4A_Clonotype_Redetection.png")],
    "FigS4B": [(RF_ + "FigS3C_cluster_span_and_sharing.png", "FigS4B-C_Cluster_Span_and_Sharing.png")],
    "FigS4C": [],
    "FigS4D": [(MF + "Supplementary 2/S2D_Temporal_EpitopeSpecificity.png", "FigS4D_Temporal_EpitopeSpecificity.png")],
    "FigS5A": [(RF_ + "Fig3supp_C_dot_plot_both_donors.png", "FigS5A_DotPlot.png")],
    "FigS5B": [(RF_ + "Fig3supp_A_cell_cycle_both_donors.png", "FigS5B_CellCycle.png")],
    "FigS5C": [(RF_ + "Fig3supp_B_module_scores_HIVvsOther_both_donors.png", "FigS5C_ModuleScores_HIV_responsive_vs_Other.png")],
    "FigS5D": [(RF_ + "Fig3supp_D_HIV_responsive_by_cluster_both_donors.png", "FigS5D_HIV_Responsive_by_Cluster.png")],
    "FigS5E": [(RF_ + "Fig3supp_E_timepoint_composition_both_donors.png", "FigS5E_Timepoint_Composition.png")],
    "FigS5F": [(RF_ + "Fig3supp_F_module_scores_2m_vs_late_both_donors.png", "FigS5F_ModuleScores_Early_vs_Late.png")],
    "FigS6A": [(MF + "Supplementary 4/S4A_ADT_heatmap.png", "FigS6A_ADT_heatmap.png")],
    "FigS6B": [(MF + "Supplementary 4/S4B_RNA_heatmap.png", "FigS6B_RNA_heatmap.png")],
    "FigS6C": [(MF + "Supplementary 4/S4C_ADT_gating.png", "FigS6C_ADT_gating.png")],
    "FigS7A": [(MF + "Supplementary 9/S9A_KIR_proportion.png", "FigS7A_KIR_proportion.png")],
    "FigS7B": [(MF + "Supplementary 9/S9B_KIR_clonal_expansion.png", "FigS7B_KIR_clonal_expansion.png")],
    "FigS7C": [(MF + "Supplementary 9/S9C_KIR_volcano.png", "FigS7C_KIR_volcano.png")],
    "FigS7D": [(MF + "Supplementary 9/S9D_KIR_shared_clonotypes.png", "FigS7D_KIR_shared_clonotypes.png")],
    "FigS8A": [(MF + "Supplementary 6/S6A_Volcano_TEM_CD8.png", "FigS8A_Volcano_TEM_CD8.png")],
    "FigS8B": [(MF + "Supplementary 6/S6B_Volcano_TEMRA_CD8.png", "FigS8B_Volcano_TEMRA_CD8.png")],
    "FigS8C": [(MF + "Supplementary 6/S6C_Volcano_CD16__Effector_CD8.png", "FigS8C_Volcano_CD16_Effector_CD8.png")],
    "FigS9A": [(MF + "Supplementary 5/S5A_composition_by_ART.png", "FigS9A_composition_by_ART.png")],
    "FigS9B": [(MF + "Supplementary 5/S5B_condition_distribution.png", "FigS9B_condition_distribution.png")],
    "FigS9C": [(RF_ + "R2m15_01_S_CD8_composition_alluvial.png", "FigS9C_CD8_composition_alluvial.png")],
    **{f"FigS10{l}": [(MF + f"Supplementary 7/S7_{l}_Volcano.png", f"FigS10{l}_Volcano.png")] for l in "ABCDEF"},
    "FigS11A-C": [(MF + "Supplementary 8/S8_Row1_pseudotime_modules.png", "FigS11A-C_pseudotime_modules.png")],
    "FigS11D": [(RF_ + "FigS11D_Stemness_vs_viral_load.png", "FigS11D_Stemness_vs_viral_load.png")],
}


def figure_folder(sheet):
    m = re.match(r"Fig(S?)(\d+)", sheet)
    return f"Supplementary Figure S{m.group(2)}" if m.group(1) else f"Figure {m.group(2)}"


def clean(v):
    if v is None or (isinstance(v, float) and not np.isfinite(v)) or v is pd.NA:
        return None
    if isinstance(v, (np.floating, float)):
        return float(f"{float(v):.6g}")
    if isinstance(v, np.integer):
        return int(v)
    if isinstance(v, np.bool_):
        return bool(v)
    return v


def write_sheet(wb, sheet, panel, what, tables, sources):
    ws = wb.create_sheet(sheet)
    bold = Font(name="Arial", bold=True, size=10)
    def brow(vals):
        cells = []
        for v in vals:
            c = WriteOnlyCell(ws, value=v); c.font = bold; cells.append(c)
        ws.append(cells)
    brow([f"{panel}. {what}"])
    ws.append(["Source: " + "; ".join(sources)])
    n = 0
    csv_dir = FIGS / figure_folder(sheet) / "source_data"
    csv_dir.mkdir(parents=True, exist_ok=True)
    for k, t in enumerate(tables):
        t = flat(t)
        for c in t.columns:
            if c.upper().startswith("UMAP") or c.startswith("wnnUMAP"):
                t[c] = t[c].round(3)
        t.to_csv(csv_dir / (f"{sheet}.csv" if k == 0 else f"{sheet}_table{k + 1}.csv"), index=False, float_format="%.6g")
        ws.append([])
        brow(list(t.columns))
        for row in t.itertuples(index=False, name=None):
            ws.append([clean(v) for v in row])
        n += len(t)
    return n


def copy_images(sheet):
    out = []
    for src, name in IMAGES[sheet]:
        if not (REPO / src).exists():
            raise FileNotFoundError(f"{sheet}: panel image {src} is missing; run {SCRIPT[sheet]}")
        dest = FIGS / figure_folder(sheet) / name
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(REPO / src, dest)
        out.append((src, name))
    return out


def write_readme(built):
    L = ["# Figures in manuscript order", "",
         "Panels are named by the figure and panel letters of the revised manuscript. Each figure folder holds the panel",
         "images and, in `source_data/`, the numbers behind every panel (the same tables as the sheets of",
         "`Manuscript/TARA_SourceData.xlsx`).", "",
         "The figure scripts write each panel under the working name it had when the script was written. This folder is",
         "assembled from those outputs by `Scripts/4. Revision/32.Build_Source_Data_Workbook.py`, which holds the map from",
         "working name to manuscript panel. The table lists, for each panel, the script that draws it and the working name",
         "of its image. Figure 3A is a schematic with flow cytometry gates and has no file here.", ""]
    cur = None
    for r in built:
        if r["folder"] != cur:
            cur = r["folder"]
            L += ["", f"## {cur}", "", "| Panel | Contents | Image | Source data | Script | Working name of the image |", "|---|---|---|---|---|---|"]
        img = "<br>".join(f"`{n}`" for _, n in r["images"]) or "not drawn by a repository script" if r["sheet"] != "FigS4C" else "see Supplementary Figure S4B"
        work = "<br>".join(f"`{s}`" for s, _ in r["images"]) or ""
        L.append(f"| {r['panel']} | {r['contents']} | {img} | `source_data/{r['sheet']}.csv`" + (f" (+{r['tables'] - 1} more)" if r["tables"] > 1 else "")
                 + f" | `{SCRIPT[r['sheet']]}` | {work} |")
    (FIGS / "README.md").write_text("\n".join(L) + "\n")


def main():
    if FIGS.exists():
        assert FIGS.name == "Figures", f"refusing to rebuild {FIGS}: the folder must be named Figures"
        shutil.rmtree(FIGS)
    wb = Workbook(write_only=True)
    idx = wb.create_sheet("Index")
    built = []
    for sheet, panel, what, fn in PANELS:
        used.clear()
        res = fn()
        tables = list(res) if isinstance(res, tuple) else [res]
        srcs = sorted(set(used))
        n = write_sheet(wb, sheet, panel, what, tables, srcs)
        imgs = copy_images(sheet)
        built.append({"panel": panel, "sheet": sheet, "folder": figure_folder(sheet), "contents": what, "rows": n, "tables": len(tables),
                      "images": imgs, "source_files": "; ".join(srcs)})
        print(f"{sheet:11s} {n:7d} rows  {len(tables)} table(s)  <- {len(srcs)} file(s)  {len(imgs)} image(s)")
    b = Font(name="Arial", bold=True, size=10)
    def brow(vals):
        cells = []
        for v in vals:
            c = WriteOnlyCell(idx, value=v); c.font = b; cells.append(c)
        idx.append(cells)
    brow(["Source Data. Numerical data behind the main and supplementary figures; one sheet per panel."])
    idx.append(["Each sheet starts with the panel and its source files in the analysis repository; tables start at the bold header row. "
                "Cell-level sheets have one row per cell, sample-level sheets one row per sample or participant."])
    idx.append([])
    brow(["Panel", "Sheet", "Contents", "Rows", "Tables"])
    for r in built:
        idx.append([r["panel"], r["sheet"], r["contents"], r["rows"], r["tables"]])
    for panel, why in NO_DATA:
        idx.append([panel, "none", why, 0, 0])
    OUT.parent.mkdir(parents=True, exist_ok=True)
    wb.save(OUT)
    write_readme(built)
    ix = pd.DataFrame(built)
    ix["image_files"] = ix.images.map(lambda v: "; ".join(n for _, n in v)); ix["image_working_names"] = ix.images.map(lambda v: "; ".join(s for s, _ in v))
    ix["script"] = ix.sheet.map(SCRIPT)
    ix.drop(columns=["images"]).to_csv(TAB / "Source_Data_panel_index.csv", index=False)
    print(f"\n{len(built)} sheets, {sum(r['rows'] for r in built):,} rows -> {OUT.name} ({OUT.stat().st_size / 1e6:.1f} MB); "
          f"{sum(len(r['images']) for r in built)} panel images -> {FIGS.name}/")


if __name__ == "__main__":
    main()
