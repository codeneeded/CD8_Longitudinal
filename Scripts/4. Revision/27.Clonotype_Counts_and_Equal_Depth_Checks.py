#!/usr/bin/env python3
"""
Clonotype counts quoted in the manuscript, and a check that the clonal-expansion
and persistence conclusions do not depend on how many cells each sample yielded.

(1) Clonotype size distribution of the re-clustered HEI CD8 dataset (Figures 4-5),
    one clonotype per sample: total, expanded (clonal frequency > 1), two-cell.
    Clonal frequency is the scRepertoire value, counted over all cells of the
    sample that carry the clonotype, so cell numbers are given both ways: as the
    summed clonal frequency (all cells of the sample) and as the cells that sit
    in the re-clustered CD8 dataset.
(2) Expanded HEI clonotypes in the six CD8 clusters of the whole-PBMC dataset
    (Figures 1-2), counted once per participant.
(3) Fraction of each sample's CD8 TCR repertoire in expanded clonotypes, as
    recorded and after down-sampling every sample to the same number of cells.
(4) Persistence of expanded clonotypes with every timepoint of a participant
    down-sampled to the same number of TCR-bearing cells.

In : Analysis/Participant_Level/cell_metadata_CD8_HEI.csv.gz, cell_metadata_PBMC.csv.gz   (script 24)
Out: Reviewer_Comments/Tables/Clonotype_size_distribution.csv
     Reviewer_Comments/Tables/Fig2A_expanded_fraction_equal_depth.csv
     Reviewer_Comments/Tables/FigS4A_persistence_equal_depth.csv
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import numpy as np
import pandas as pd
from scipy import stats
from config_participant_level import META, TAB, LONGITUDINAL

CD8_CLUSTERS = ["TEMRA/CTL CD8", "Naive 1 CD8", "Naive 2 CD8", "Naive Intermediate CD8", "Tex CD8", "Tscm CD8"]
rng = np.random.default_rng(42)
mw = lambda a, b: stats.mannwhitneyu(a, b, alternative="two-sided").pvalue

# ---- (1) re-clustered CD8 dataset ------------------------------------------
c = pd.read_csv(META / "cell_metadata_CD8_HEI.csv.gz", low_memory=False)
c = c[c["CTstrict"].notna()].copy(); c["cf"] = pd.to_numeric(c["clonalFrequency"], errors="coerce")
sc = c.groupby(["orig.ident", "CTstrict"]).agg(cf=("cf", "first")).reset_index()
n_cl, n_exp, n_two = len(sc), int((sc.cf > 1).sum()), int((sc.cf == 2).sum())
freq_exp, freq_two = int(sc.loc[sc.cf > 1, "cf"].sum()), int(sc.loc[sc.cf == 2, "cf"].sum())
cells_exp, cells_two = int((c.cf > 1).sum()), int((c.cf == 2).sum())
rows = [("Dataset", "re-clustered HEI CD8 (Figures 4-5), clonotypes counted per sample"),
        ("CD8 T cells with a TCR", len(c)), ("Clonotypes", n_cl), ("Expanded clonotypes (more than one cell)", n_exp),
        ("Expanded clonotypes with exactly two cells", n_two),
        ("Two-cell clonotypes, % of expanded clonotypes", round(100 * n_two / n_exp, 1)),
        ("Cells of expanded clonotypes (summed clonal frequency)", freq_exp),
        ("Cells of two-cell clonotypes (summed clonal frequency)", freq_two),
        ("Cells of two-cell clonotypes, % of cells of expanded clonotypes", round(100 * freq_two / freq_exp, 1)),
        ("Cells of expanded clonotypes within the re-clustered CD8 dataset", cells_exp),
        ("Cells of two-cell clonotypes within the re-clustered CD8 dataset", cells_two),
        ("Cells of two-cell clonotypes within the dataset, % of cells of expanded clonotypes within the dataset",
         round(100 * cells_two / cells_exp, 1))]

# ---- (2) whole-PBMC dataset, six CD8 clusters -------------------------------
a = pd.read_csv(META / "cell_metadata_PBMC.csv.gz", low_memory=False)
a = a[a["CTstrict"].notna()].copy(); a["cf"] = pd.to_numeric(a["clonalFrequency"], errors="coerce")
a["isCD8"] = a["Annotation"].isin(CD8_CLUSTERS)
hei = a[(a.Condition == "HEI") & a.isCD8 & (a.cf > 1)]
rows += [("Dataset ", "whole-PBMC dataset (Figures 1-2), six CD8 clusters, HEI, all timepoints"),
         ("Expanded clonotypes, counted once per participant", hei.groupby(["PID", "CTstrict"]).ngroups)]
pd.DataFrame(rows, columns=["quantity", "value"]).to_csv(TAB / "Clonotype_size_distribution.csv", index=False)
print(pd.DataFrame(rows, columns=["quantity", "value"]).to_string(index=False))

# ---- (3) expanded fraction of the CD8 repertoire at equal depth ----------------
c8 = a[a.isCD8]
depth = int(c8.groupby("orig.ident").size().min())
grp = a.groupby("orig.ident").agg(participant=("PID", "first"), condition=("Condition", "first"), tg=("Timepoint_Group", "first"))
out = []
for s, g in c8.groupby("orig.ident"):
    v = g["CTstrict"].values; sub = []
    for _ in range(200):
        _, n = np.unique(rng.choice(v, depth, replace=False), return_counts=True); sub.append(100 * n[n > 1].sum() / depth)
    out.append({"sample": s, "participant": grp.loc[s, "participant"], "condition": grp.loc[s, "condition"],
                "ART_group": grp.loc[s, "tg"] if isinstance(grp.loc[s, "tg"], str) else grp.loc[s, "condition"],
                "n_CD8_cells_with_TCR": len(g), "pct_in_expanded_clonotypes": 100 * (g.cf > 1).mean(),
                "pct_in_expanded_clonotypes_equal_depth": float(np.mean(sub)), "equal_depth_cells": depth})
e = pd.DataFrame(out)
ent = e[e.ART_group.isin(["PreART_Entry", "HEU", "HUU"])]
for col in ("pct_in_expanded_clonotypes", "pct_in_expanded_clonotypes_equal_depth"):
    h, u = ent.loc[ent.condition == "HEI", col], ent.loc[ent.condition != "HEI", col]
    pre, sup, uns = (e.loc[e.ART_group == k, col] for k in ("PreART_Entry", "PostART_Suppressed", "PostART_Unsuppressed"))
    print(f"{col}: entry HEI median {h.median():.1f} vs HEU/HUU {u.median():.1f}, p = {mw(h, u):.4f}; "
          f"pre-ART {pre.median():.1f} vs post-ART {pd.concat([sup, uns]).median():.1f}, p = {mw(pre, pd.concat([sup, uns])):.4f}; "
          f"suppressed vs unsuppressed p = {mw(sup, uns):.3f}")
print("depth vs expanded fraction:", stats.spearmanr(e.n_CD8_cells_with_TCR, e.pct_in_expanded_clonotypes))
e.round(2).to_csv(TAB / "Fig2A_expanded_fraction_equal_depth.csv", index=False)

# ---- (4) persistence at equal depth (all TCR-bearing cells, five longitudinal participants)
h5 = a[a.PID.isin(LONGITUDINAL)]
obs = h5[h5.cf > 1].groupby(["PID", "CTstrict"])["orig.ident"].nunique().reset_index(name="n_timepoints")
obs = obs.groupby("PID").agg(expanded=("n_timepoints", "size"), persistent=("n_timepoints", lambda z: int((z >= 2).sum())))
per = []
for pid, g in h5.groupby("PID"):
    dmin = int(g.groupby("orig.ident").size().min()); res = []
    for _ in range(100):
        z = pd.concat([gs.iloc[rng.choice(len(gs), dmin, replace=False)][["orig.ident", "CTstrict"]] for _, gs in g.groupby("orig.ident")])
        n = z.groupby(["orig.ident", "CTstrict"]).size().reset_index(name="n"); n = n[n.n > 1]
        nt = n.groupby("CTstrict")["orig.ident"].nunique(); res.append((len(nt), int((nt >= 2).sum())))
    r = np.array(res)
    per.append({"participant": pid, "expanded_clonotypes": int(obs.loc[pid, "expanded"]),
                "expanded_at_two_or_more_timepoints": int(obs.loc[pid, "persistent"]),
                "pct_persistent": 100 * obs.loc[pid, "persistent"] / obs.loc[pid, "expanded"],
                "equal_depth_cells_per_timepoint": dmin, "equal_depth_expanded_clonotypes": r[:, 0].mean(),
                "equal_depth_persistent": r[:, 1].mean(), "equal_depth_pct_persistent": 100 * (r[:, 1] / r[:, 0]).mean()})
p = pd.DataFrame(per); p.round(1).to_csv(TAB / "FigS4A_persistence_equal_depth.csv", index=False)
print(p.round(1).to_string(index=False))
