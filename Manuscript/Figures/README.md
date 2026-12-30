# Figures in manuscript order

Panels are named by the figure and panel letters of the revised manuscript. Each figure folder holds the panel
images and, in `source_data/`, the numbers behind every panel (the same tables as the sheets of
`Manuscript/TARA_SourceData.xlsx`).

The figure scripts write each panel under the working name it had when the script was written. This folder is
assembled from those outputs by `Scripts/4. Revision/32.Build_Source_Data_Workbook.py`, which holds the map from
working name to manuscript panel. The table lists, for each panel, the script that draws it and the working name
of its image. Figure 3A is a schematic with flow cytometry gates and has no file here.


## Figure 1

| Panel | Contents | Image | Source data | Script | Working name of the image |
|---|---|---|---|---|---|
| Figure 1A | WNN UMAP coordinates and broad lineage of each entry-visit cell (n = 79,705) | `Fig1A_Total_UMAP.png` | `source_data/Fig1A.csv` | `Scripts/3. Manuscript/Figure_1.R` | `Manuscript/Figure 1/Fig1A_Total_UMAP_colored.png` |
| Figure 1B | CD3E and CD8A RNA and CD3 and CD8A surface protein of each entry-visit cell | `Fig1B_CD3_CD8_FeaturePlots.png` | `source_data/Fig1B.csv` | `Scripts/3. Manuscript/Figure_1.R` | `Manuscript/Figure 1/Fig1B_CD3_CD8_FeaturePlots.png` |
| Figure 1C | WNN UMAP coordinates with the six CD8 clusters; other cells are 'Other' | `Fig1C_CD8_Cluster_UMAP.png` | `source_data/Fig1C.csv` | `Scripts/3. Manuscript/Figure_1.R` | `Manuscript/Figure 1/Fig1D_CD8_Cluster_UMAP_colored.png` |
| Figure 1D | Surface protein dot plot of the six CD8 clusters: percentage of cells expressing and scaled mean | `Fig1D_Surface_Protein_DotPlot.png` | `source_data/Fig1D.csv` | `Scripts/4. Revision/16.Deferred_Manuscript_Panels.R` | `Reviewer_Comments/Figures/R2M1b_03_Fig1C_bubble_ADT.png` |
| Figure 1E | Transcript dot plot of the six CD8 clusters: percentage of cells expressing and scaled mean | `Fig1E_Transcript_DotPlot.png` | `source_data/Fig1E.csv` | `Scripts/4. Revision/16.Deferred_Manuscript_Panels.R` | `Reviewer_Comments/Figures/R2M1b_04_Fig1C_bubble_RNA.png` |
| Figure 1F | TEMRA/CTL CD8 cells as a percentage of PBMC, one row per infant | `Fig1F_TEMRA_Proportion.png` | `source_data/Fig1F.csv` | `Scripts/3. Manuscript/Figure_1.R` | `Manuscript/Figure 1/Fig1E_TEMRA_Proportion.png` |
| Figure 1G | Tex CD8 cells as a percentage of PBMC and plasma viral load at entry, one row per HEI infant | `Fig1G_Tex_VL_Correlation.png` | `source_data/Fig1G.csv` | `Scripts/3. Manuscript/Figure_1.R` | `Manuscript/Figure 1/Fig1F_Tex_VL_Correlation.png` |

## Figure 2

| Panel | Contents | Image | Source data | Script | Working name of the image |
|---|---|---|---|---|---|
| Figure 2A, left | WNN UMAP coordinates and clone-size category of each cell, by exposure group (n = 126,435) | `Fig2A_left_ClonalExpansion_UMAP.png` | `source_data/Fig2A_left.csv` | `Scripts/3. Manuscript/Figure_2.R` | `Manuscript/Figure 2/Fig2A_i_ClonalExpansion_UMAP.png` |
| Figure 2A, right | Cells per clone-size category in each CD8 cluster | `Fig2A_right_ClonalOccupy_CD8clusters.png` | `source_data/Fig2A_right.csv` | `Scripts/3. Manuscript/Figure_2.R` | `Manuscript/Figure 2/Fig2A_ii_ClonalOccupy_CD8clusters.png` |
| Figure 2B, top | Cells of the top 20 expanded clonotypes at each timepoint, per participant | `Fig2B_Alluvial_CP003.png`<br>`Fig2B_Alluvial_CP006.png`<br>`Fig2B_Alluvial_CP013.png`<br>`Fig2B_Alluvial_CP018.png`<br>`Fig2B_Alluvial_CP020.png` | `source_data/Fig2B_alluvial.csv` | `Scripts/3. Manuscript/Figure_2.R` | `Manuscript/Figure 2/Fig2B_Alluvial_CP003.png`<br>`Manuscript/Figure 2/Fig2B_Alluvial_CP006.png`<br>`Manuscript/Figure 2/Fig2B_Alluvial_CP013.png`<br>`Manuscript/Figure 2/Fig2B_Alluvial_CP018.png`<br>`Manuscript/Figure 2/Fig2B_Alluvial_CP020.png` |
| Figure 2B, bottom | Plasma viral load and CD4 count by age, per participant | `Fig2B_Clinical_CP003.png`<br>`Fig2B_Clinical_CP006.png`<br>`Fig2B_Clinical_CP013.png`<br>`Fig2B_Clinical_CP018.png`<br>`Fig2B_Clinical_CP020.png` | `source_data/Fig2B_clinical.csv` | `Scripts/3. Manuscript/Figure_2.R` | `Manuscript/Figure 2/Fig2B_Clinical_CP003.png`<br>`Manuscript/Figure 2/Fig2B_Clinical_CP006.png`<br>`Manuscript/Figure 2/Fig2B_Clinical_CP013.png`<br>`Manuscript/Figure 2/Fig2B_Clinical_CP018.png`<br>`Manuscript/Figure 2/Fig2B_Clinical_CP020.png` |
| Figure 2C | Expanded clonotypes per predicted antigen category (one square each on the panel), per participant | `Fig2C_Waffle.png`<br>`Fig2C_Waffle_Legend.png` | `source_data/Fig2C.csv` | `Scripts/3. Manuscript/Figure_2.R` | `Manuscript/Figure 2/Fig2C_Waffle_Combined.png`<br>`Manuscript/Figure 2/Fig2C_Waffle_Legend.png` |

## Figure 3

| Panel | Contents | Image | Source data | Script | Working name of the image |
|---|---|---|---|---|---|
| Figure 3B | UMAP coordinates, cluster, participant and HIV-responsive status of each stimulated cell (n = 8,359) | `Fig3B_UMAP_Annotated.png`<br>`Fig3B_UMAP_HIV_Responsive.png` | `source_data/Fig3B.csv` | `Scripts/CP018 - FACTseq/14.Joint_UMAPs_Annotated.R` | `Reviewer_Comments/Figures/Fig3B_UMAP_annotated.png`<br>`Reviewer_Comments/Figures/Fig3B_UMAP_HIV_responsive.png` |
| Figure 3C | HIV-responsive clonotypes by number of timepoints detected, per participant | `Fig3C_Timepoints_Detected.png` | `source_data/Fig3C.csv` | `Scripts/CP018 - FACTseq/17.Figure3_Both_Donors.R` | `Reviewer_Comments/Figures/Fig3E_persistence_both_donors.png` |
| Figure 3D | Cells per HIV-responsive clonotype at each timepoint (clonotypes detected at two or more timepoints) | `Fig3D_Alluvial.png` | `source_data/Fig3D.csv` | `Scripts/CP018 - FACTseq/17.Figure3_Both_Donors.R` | `Reviewer_Comments/Figures/Fig3C_alluvial_both_donors.png` |
| Figure 3E | Percentage of matched ex vivo cells expressing each functional gene, per participant | `Fig3E_Functional_Profile.png` | `source_data/Fig3E.csv` | `Scripts/CP018 - FACTseq/17.Figure3_Both_Donors.R` | `Reviewer_Comments/Figures/Fig3D_functional_profile_both_donors.png` |
| Figure 3F | Cluster distribution of matched ex vivo cells, per participant | `Fig3F_ExVivo_Clusters.png` | `source_data/Fig3F.csv` | `Scripts/CP018 - FACTseq/17.Figure3_Both_Donors.R` | `Reviewer_Comments/Figures/Fig3F_TARA_clusters_both_donors.png` |

## Figure 4

| Panel | Contents | Image | Source data | Script | Working name of the image |
|---|---|---|---|---|---|
| Figure 4A-C | WNN UMAP coordinates of each HEI CD8 cell (n = 18,843) with sub-cluster, ART status and clone-size category | `Fig4A_UMAP_CD8_subclusters.png`<br>`Fig4B_UMAP_ART_status.png`<br>`Fig4C_UMAP_cloneSize.png` | `source_data/Fig4A-C.csv` | `Scripts/3. Manuscript/Figure_4.R` | `Manuscript/Figure 4/Fig4A_UMAP_CD8_subclusters.png`<br>`Manuscript/Figure 4/Fig4C_UMAP_ART_status.png`<br>`Manuscript/Figure 4/Fig4B_UMAP_cloneSize.png` |
| Figure 4D | Percentage of clonally expanded cells among effector clusters, one row per sample | `Fig4D_PctExpanding_perSample.png` | `source_data/Fig4D.csv` | `Scripts/3. Manuscript/Figure_4.R` | `Manuscript/Figure 4/Fig4D_PctExpanding_perSample.png` |
| Figure 4E | MAST results, expanded cells of suppressed vs unsuppressed samples, all effector clusters | `Fig4E_Volcano_AllClusters.png` | `source_data/Fig4E.csv` | `Scripts/3. Manuscript/Figure_4.R` | `Manuscript/Figure 4/Fig4E_Volcano_AllClusters.png` |
| Figure 4F | Cohen's d and BH-adjusted p value per module, effector cluster and comparison | `Fig4F_CohenD_AllComparisons.png` | `source_data/Fig4F.csv` | `Scripts/3. Manuscript/Figure_4.R` | `Manuscript/Figure 4/Fig4F_CohenD_AllComparisons_all.png` |

## Figure 5

| Panel | Contents | Image | Source data | Script | Working name of the image |
|---|---|---|---|---|---|
| Figure 5A | Monocle3 pseudotime of each cell on the WNN UMAP; second table: cluster positions that anchor the arrows | `Fig5A_Pseudotime_UMAP.png` | `source_data/Fig5A.csv` (+1 more) | `Scripts/3. Manuscript/Figure_5b_Trajectory_FateArrows.R` | `Manuscript/Figure 5/Fig5A_alt_FateArrows_pseudotime_UMAP.png` |
| Figure 5B | Cells of each naive-branch population by ART status; second table: Fisher enrichment tests | `Fig5B_Naive_branch_composition.png` | `source_data/Fig5B.csv` (+1 more) | `Scripts/3. Manuscript/Figure_5.R` | `Manuscript/Figure 5/Fig5F_Naive_branch_composition.png` |
| Figure 5C | Monocle3 pseudotime of each cell with ART status | `Fig5C_Pseudotime_density.png` | `source_data/Fig5C.csv` | `Scripts/3. Manuscript/Figure_5.R` | `Manuscript/Figure 5/Fig5B_Pseudotime_density.png` |
| Figure 5D-E | Exhaustion and type I IFN-associated module scores of each expanded effector cell along pseudotime | `Fig5D_Exhaustion_pseudotime.png`<br>`Fig5E_TypeI_IFN_pseudotime.png` | `source_data/Fig5D-E.csv` | `Scripts/3. Manuscript/Figure_5.R` | `Manuscript/Figure 5/Fig5C_Exhaustion_pseudotime.png`<br>`Manuscript/Figure 5/Fig5D_IFN_memory_pseudotime.png` |
| Figure 5F | Per-sample mean exhaustion score of expanded effector cells and plasma viral load (Supplementary Table S1 values) | `Fig5F_Exhaustion_vs_viral_load.png` | `source_data/Fig5F.csv` | `Scripts/4. Revision/30.Viral_Load_Panels_Table_S1_Values.R` | `Reviewer_Comments/Figures/Fig5F_Exhaustion_vs_viral_load.png` |

## Supplementary Figure S1

| Panel | Contents | Image | Source data | Script | Working name of the image |
|---|---|---|---|---|---|
| Supplementary Figure S1A | Surface protein dot plot across broad PBMC lineages | `FigS1A_PBMC_Lineage_DotPlot.png` | `source_data/FigS1A.csv` | `Scripts/3. Manuscript/Figure_1.R` | `Manuscript/Supplementary 1/S1A_PBMC_Lineage_DotPlot.png` |
| Supplementary Figure S1B | WNN UMAP coordinates and cluster of every cell (n = 126,435) | `FigS1B_All_Cluster_UMAP.png` | `source_data/FigS1B.csv` | `Scripts/2. Analysis/2. WNN_Annotation.R` | `Analysis/Annotation/Cluster_Plot/TARA_Detailed_UMAP.png` |
| Supplementary Figure S1C | Genes with adjusted p < 0.05 per cluster, HEI vs HEU before ART (MAST) | `FigS1C_DE_Counts_HEI_vs_HEU.png` | `source_data/FigS1C.csv` | `Scripts/2. Analysis/2. WNN_Annotation.R` | `Analysis/Differential_Expression/HEIvsHEU_PreART/Summary_DE_Counts_HEI_vs_HEU.png` |
| Supplementary Figure S1D | Genes with adjusted p < 0.05 per cluster, HEU vs HUU at entry (MAST) | `FigS1D_DE_Counts_HEU_vs_HUU.png` | `source_data/FigS1D.csv` | `Scripts/2. Analysis/2. WNN_Annotation.R` | `Analysis/Differential_Expression/HEUvsHUU/Summary_DE_Counts_HEU_vs_HUU.png` |
| Supplementary Figure S1E | MAST log2 fold change and adjusted p of the interferon-stimulated genes shown (Naive 1 CD4 and Naive 1 CD8) | not drawn by a repository script | `source_data/FigS1E.csv` | `Scripts/2. Analysis/2. WNN_Annotation.R (MAST results; the panel itself is not drawn by a repository script)` |  |

## Supplementary Figure S2

| Panel | Contents | Image | Source data | Script | Working name of the image |
|---|---|---|---|---|---|
| Supplementary Figure S2A | Transcript dot plot of the CD8 clusters with other PBMC lineages as reference rows | `FigS2A_Transcript_DotPlot_PBMC_scale.png` | `source_data/FigS2A.csv` | `Scripts/4. Revision/17.Lineage_Markers_PBMC_Scale.R` | `Reviewer_Comments/Figures/R2M1b_05_bubble_RNA_PBMCscale.png` |
| Supplementary Figure S2B | Percentage of cells expressing each surface protein in Naive 1 and Naive 2 CD8 (top 20 by difference) | `FigS2B_Naive1_vs_Naive2_ADT.png` | `source_data/FigS2B.csv` | `Scripts/3. Manuscript/Figure_1.R` | `Manuscript/Supplementary 1/S1C_Naive1_vs_Naive2_ADT.png` |
| Supplementary Figure S2C | CD45RO, CD45RA and CD95 (FAS) protein of each cell in the sub-gated parent cluster, with gate | `FigS2C_CD8_SubGating.png` | `source_data/FigS2C.csv` | `Scripts/4. Revision/22.Subgating_UMAP_and_Source_Cluster.R; Scripts/3. Manuscript/Figure_1.R` | `Reviewer_Comments/Figures/FigS1B_subgating.png` |
| Supplementary Figure S2D | Frequency of each CD8 cluster as a percentage of CD8 T cells and of PBMC, one row per infant and cluster | `FigS2D_Cluster_Frequency_CD8_denominator.png` | `source_data/FigS2D.csv` | `Scripts/4. Revision/19.Cluster_Frequency_CD8_Denominator.R` | `Reviewer_Comments/Figures/Fig1F_S2D_cluster_frequency_CD8_denominator.png` |
| Supplementary Figure S2E | Frequency of each CD8 cluster and plasma viral load at entry, one row per HEI infant and cluster | `FigS2E_VL_Correlation_CD8_denominator.png` | `source_data/FigS2E.csv` | `Scripts/4. Revision/19.Cluster_Frequency_CD8_Denominator.R` | `Reviewer_Comments/Figures/Fig1G_S2E_VL_correlation_CD8_denominator.png` |

## Supplementary Figure S3

| Panel | Contents | Image | Source data | Script | Working name of the image |
|---|---|---|---|---|---|
| Supplementary Figure S3A | Clonal frequency of each TCR-bearing CD8 cell (left); expanded cells per exposure group (right, second table) | `FigS3A_CloneSizeDistribution.png` | `source_data/FigS3A.csv` (+1 more) | `Scripts/3. Manuscript/Figure_2.R` | `Manuscript/Supplementary 2/S2A_CloneSizeDistribution.png` |
| Supplementary Figure S3B | Cells in expanded clonotypes as a percentage of TCR-recovered CD8 cells, one row per sample | `FigS3B_Expanded_Cell_Frequency.png` | `source_data/FigS3B.csv` | `Scripts/4. Revision/13.Clonotype_Frequencies.R` | `Reviewer_Comments/Figures/R2M2b_02_clonotype_frequency.png` |

## Supplementary Figure S4

| Panel | Contents | Image | Source data | Script | Working name of the image |
|---|---|---|---|---|---|
| Supplementary Figure S4A | Expanded clonotypes detected at one or at two or more timepoints, per participant | `FigS4A_Clonotype_Redetection.png` | `source_data/FigS4A.csv` | `Scripts/3. Manuscript/Figure_2.R` | `Manuscript/Supplementary 2/S2B_ClonalPersistence.png` |
| Supplementary Figure S4B | Number of CD8 clusters occupied by each expanded clonotype (n = 821) | `FigS4B-C_Cluster_Span_and_Sharing.png` | `source_data/FigS4B.csv` | `Scripts/4. Revision/21.Naive_Comparisons_and_Clone_Sharing.R; Scripts/3. Manuscript/Figure_2.R` | `Reviewer_Comments/Figures/FigS3C_cluster_span_and_sharing.png` |
| Supplementary Figure S4C | Expanded clonotypes shared between each pair of CD8 clusters | see Supplementary Figure S4B | `source_data/FigS4C.csv` | `Scripts/4. Revision/21.Naive_Comparisons_and_Clone_Sharing.R; Scripts/3. Manuscript/Figure_2.R` |  |
| Supplementary Figure S4D | Expanded clonotypes per predicted antigen category at each timepoint, per participant | `FigS4D_Temporal_EpitopeSpecificity.png` | `source_data/FigS4D.csv` | `Scripts/3. Manuscript/Figure_2.R` | `Manuscript/Supplementary 2/S2D_Temporal_EpitopeSpecificity.png` |

## Supplementary Figure S5

| Panel | Contents | Image | Source data | Script | Working name of the image |
|---|---|---|---|---|---|
| Supplementary Figure S5A | Marker gene dot plot across the six stimulated CD8 populations | `FigS5A_DotPlot.png` | `source_data/FigS5A.csv` | `Scripts/CP018 - FACTseq/17.Figure3_Both_Donors.R` | `Reviewer_Comments/Figures/Fig3supp_C_dot_plot_both_donors.png` |
| Supplementary Figure S5B | Cell cycle phase by population, per participant | `FigS5B_CellCycle.png` | `source_data/FigS5B.csv` | `Scripts/CP018 - FACTseq/17.Figure3_Both_Donors.R` | `Reviewer_Comments/Figures/Fig3supp_A_cell_cycle_both_donors.png` |
| Supplementary Figure S5C | Module scores of HIV-responsive and other cells: n and median per participant; second table: tests | `FigS5C_ModuleScores_HIV_responsive_vs_Other.png` | `source_data/FigS5C.csv` (+1 more) | `Scripts/CP018 - FACTseq/17.Figure3_Both_Donors.R` | `Reviewer_Comments/Figures/Fig3supp_B_module_scores_HIVvsOther_both_donors.png` |
| Supplementary Figure S5D | HIV-responsive cells per population, per participant | `FigS5D_HIV_Responsive_by_Cluster.png` | `source_data/FigS5D.csv` | `Scripts/CP018 - FACTseq/17.Figure3_Both_Donors.R` | `Reviewer_Comments/Figures/Fig3supp_D_HIV_responsive_by_cluster_both_donors.png` |
| Supplementary Figure S5E | Timepoint composition of each population, per participant | `FigS5E_Timepoint_Composition.png` | `source_data/FigS5E.csv` | `Scripts/CP018 - FACTseq/17.Figure3_Both_Donors.R` | `Reviewer_Comments/Figures/Fig3supp_E_timepoint_composition_both_donors.png` |
| Supplementary Figure S5F | Module scores of HIV-responsive cells at the early and late timepoint: n and median; second table: tests | `FigS5F_ModuleScores_Early_vs_Late.png` | `source_data/FigS5F.csv` (+1 more) | `Scripts/CP018 - FACTseq/17.Figure3_Both_Donors.R` | `Reviewer_Comments/Figures/Fig3supp_F_module_scores_2m_vs_late_both_donors.png` |

## Supplementary Figure S6

| Panel | Contents | Image | Source data | Script | Working name of the image |
|---|---|---|---|---|---|
| Supplementary Figure S6A | Mean surface protein expression per CD8 sub-cluster, row-normalised to 0-1 | `FigS6A_ADT_heatmap.png` | `source_data/FigS6A.csv` | `Scripts/3. Manuscript/Supliment_4_9.R` | `Manuscript/Supplementary 4/S4A_ADT_heatmap.png` |
| Supplementary Figure S6B | Mean RNA expression per CD8 sub-cluster, row-normalised to 0-1 | `FigS6B_RNA_heatmap.png` | `source_data/FigS6B.csv` | `Scripts/3. Manuscript/Supliment_4_9.R` | `Manuscript/Supplementary 4/S4B_RNA_heatmap.png` |
| Supplementary Figure S6C | CD45RO and CD95 (FAS) protein of each cell in the naive source clusters, with gate | `FigS6C_ADT_gating.png` | `source_data/FigS6C.csv` | `Scripts/3. Manuscript/Supliment_4_9.R` | `Manuscript/Supplementary 4/S4C_ADT_gating.png` |

## Supplementary Figure S7

| Panel | Contents | Image | Source data | Script | Working name of the image |
|---|---|---|---|---|---|
| Supplementary Figure S7A | KIR+ innate-like CD8 cells by ART status | `FigS7A_KIR_proportion.png` | `source_data/FigS7A.csv` | `Scripts/3. Manuscript/Supliment_4_9.R` | `Manuscript/Supplementary 9/S9A_KIR_proportion.png` |
| Supplementary Figure S7B | Clonal frequency of each KIR+ innate-like CD8 cell with ART status | `FigS7B_KIR_clonal_expansion.png` | `source_data/FigS7B.csv` | `Scripts/3. Manuscript/Supliment_4_9.R` | `Manuscript/Supplementary 9/S9B_KIR_clonal_expansion.png` |
| Supplementary Figure S7C | MAST results, KIR+ innate-like CD8 cells of suppressed vs unsuppressed samples | `FigS7C_KIR_volcano.png` | `source_data/FigS7C.csv` | `Scripts/3. Manuscript/Supliment_4_9.R` | `Manuscript/Supplementary 9/S9C_KIR_volcano.png` |
| Supplementary Figure S7D | Cells of the top KIR+ clonotypes in each CD8 sub-cluster | `FigS7D_KIR_shared_clonotypes.png` | `source_data/FigS7D.csv` | `Scripts/3. Manuscript/Supliment_4_9.R` | `Manuscript/Supplementary 9/S9D_KIR_shared_clonotypes.png` |

## Supplementary Figure S8

| Panel | Contents | Image | Source data | Script | Working name of the image |
|---|---|---|---|---|---|
| Supplementary Figure S8A | MAST results, expanded cells of suppressed vs unsuppressed samples, TEM CD8 | `FigS8A_Volcano_TEM_CD8.png` | `source_data/FigS8A.csv` | `Scripts/3. Manuscript/Supliment_4_9.R` | `Manuscript/Supplementary 6/S6A_Volcano_TEM_CD8.png` |
| Supplementary Figure S8B | MAST results, expanded cells of suppressed vs unsuppressed samples, TEMRA CD8 | `FigS8B_Volcano_TEMRA_CD8.png` | `source_data/FigS8B.csv` | `Scripts/3. Manuscript/Supliment_4_9.R` | `Manuscript/Supplementary 6/S6B_Volcano_TEMRA_CD8.png` |
| Supplementary Figure S8C | MAST results, expanded cells of suppressed vs unsuppressed samples, CD16+ Effector CD8 | `FigS8C_Volcano_CD16_Effector_CD8.png` | `source_data/FigS8C.csv` | `Scripts/3. Manuscript/Supliment_4_9.R` | `Manuscript/Supplementary 6/S6C_Volcano_CD16__Effector_CD8.png` |

## Supplementary Figure S9

| Panel | Contents | Image | Source data | Script | Working name of the image |
|---|---|---|---|---|---|
| Supplementary Figure S9A | Share of each CD8 sub-cluster from each ART condition (rows sum to 1) | `FigS9A_composition_by_ART.png` | `source_data/FigS9A.csv` | `Scripts/3. Manuscript/Supliment_4_9.R` | `Manuscript/Supplementary 5/S5A_composition_by_ART.png` |
| Supplementary Figure S9B | Share of each ART condition's cells in each CD8 sub-cluster (columns sum to 1) | `FigS9B_condition_distribution.png` | `source_data/FigS9B.csv` | `Scripts/3. Manuscript/Supliment_4_9.R` | `Manuscript/Supplementary 5/S5B_condition_distribution.png` |
| Supplementary Figure S9C | Share of each CD8 sub-cluster by ART status, averaged across participants | `FigS9C_CD8_composition_alluvial.png` | `source_data/FigS9C.csv` | `Scripts/4. Revision/11.Composition_Panels.R` | `Reviewer_Comments/Figures/R2m15_01_S_CD8_composition_alluvial.png` |

## Supplementary Figure S10

| Panel | Contents | Image | Source data | Script | Working name of the image |
|---|---|---|---|---|---|
| Supplementary Figure S10A | MAST results, Naive CD8 vs Naive CD8 2 | `FigS10A_Volcano.png` | `source_data/FigS10A.csv` | `Scripts/3. Manuscript/Supliment_4_9.R` | `Manuscript/Supplementary 7/S7_A_Volcano.png` |
| Supplementary Figure S10B | MAST results, Naive CD8 vs Naive CD8 3 | `FigS10B_Volcano.png` | `source_data/FigS10B.csv` | `Scripts/3. Manuscript/Supliment_4_9.R` | `Manuscript/Supplementary 7/S7_B_Volcano.png` |
| Supplementary Figure S10C | MAST results, Naive CD8 vs Naive CD8 4 | `FigS10C_Volcano.png` | `source_data/FigS10C.csv` | `Scripts/3. Manuscript/Supliment_4_9.R` | `Manuscript/Supplementary 7/S7_C_Volcano.png` |
| Supplementary Figure S10D | MAST results, Naive CD8 2 vs Naive CD8 3 | `FigS10D_Volcano.png` | `source_data/FigS10D.csv` | `Scripts/3. Manuscript/Supliment_4_9.R` | `Manuscript/Supplementary 7/S7_D_Volcano.png` |
| Supplementary Figure S10E | MAST results, Naive CD8 2 vs Naive CD8 4 | `FigS10E_Volcano.png` | `source_data/FigS10E.csv` | `Scripts/3. Manuscript/Supliment_4_9.R` | `Manuscript/Supplementary 7/S7_E_Volcano.png` |
| Supplementary Figure S10F | MAST results, Naive CD8 3 vs Naive CD8 4 | `FigS10F_Volcano.png` | `source_data/FigS10F.csv` | `Scripts/3. Manuscript/Supliment_4_9.R` | `Manuscript/Supplementary 7/S7_F_Volcano.png` |

## Supplementary Figure S11

| Panel | Contents | Image | Source data | Script | Working name of the image |
|---|---|---|---|---|---|
| Supplementary Figure S11A-C | Cytotoxicity, inflammatory-chemokine and stemness module scores of each expanded effector cell along pseudotime | `FigS11A-C_pseudotime_modules.png` | `source_data/FigS11A-C.csv` | `Scripts/3. Manuscript/Supliment_4_9.R` | `Manuscript/Supplementary 8/S8_Row1_pseudotime_modules.png` |
| Supplementary Figure S11D | Per-sample mean stemness score of expanded effector cells and plasma viral load (Supplementary Table S1 values) | `FigS11D_Stemness_vs_viral_load.png` | `source_data/FigS11D.csv` | `Scripts/4. Revision/30.Viral_Load_Panels_Table_S1_Values.R` | `Reviewer_Comments/Figures/FigS11D_Stemness_vs_viral_load.png` |
