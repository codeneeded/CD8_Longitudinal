#!/usr/bin/env python3
"""
Follow-up checks on the clonotypes of the whole-PBMC dataset (six CD8 clusters,
Figures 1-2) and on database-predicted HIV-associated clonotypes.

(1) Size distribution of the per-sample clonotypes of HEI participants in the
    six CD8 clusters. Size is the clonal frequency in the sample (all cells of
    the sample that carry the clonotype), in the count classes of Figure 2A.
(2) Cluster occupancy of the 821 expanded clonotypes (counted once per
    participant) by the number of their cells in the six CD8 clusters
    (Supplementary Figure S4B shows the totals).
(3) Database HIV-associated matches (first antigen listed, as in Figure 2C) at
    exact, one-edit and two-edit matching in HEI, HEU and HUU participants.
(4) Whether the CP003 clonotypes with a predicted HIV association in Figure 2C
    were recovered, and were responsive, in the CP003 FACT-seq libraries.
    Clonotypes are matched on the TRB chain (V gene, J gene, CDR3 nucleotides).

In : Analysis/Participant_Level/cell_metadata_PBMC.csv.gz                    (script 24)
     Analysis/Participant_Level/cell_metadata_FACTseq.csv.gz                 (script 24)
     Analysis/Participant_Level/epitope_annotation_by_edit_distance.csv.gz   (script 24b)
     Reviewer_Comments/Figures/Fig3B_UMAP_source_data.csv                    (HIV-responsive flag per cell)
Out: Reviewer_Comments/Tables/Fig2A_clonotype_size_distribution_six_clusters.csv
     Reviewer_Comments/Tables/FigS4B_cluster_occupancy_by_clonotype_size.csv
     Reviewer_Comments/Tables/Fig2C_HIV_associated_matches_by_exposure_group.csv
     Reviewer_Comments/Tables/Fig2C_CP003_HIV_associated_clonotypes_in_FACTseq.csv
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import pandas as pd
from config_participant_level import REPO, META, TAB

CD8_CLUSTERS = ["TEMRA/CTL CD8", "Naive 1 CD8", "Naive 2 CD8", "Naive Intermediate CD8", "Tex CD8", "Tscm CD8"]
a = pd.read_csv(META / "cell_metadata_PBMC.csv.gz", low_memory=False)
a = a[a["CTstrict"].notna()].copy(); a["cf"] = pd.to_numeric(a["clonalFrequency"], errors="coerce")
a["isCD8"] = a["Annotation"].isin(CD8_CLUSTERS)
hei = a[(a.Condition == "HEI") & a.isCD8]

# ---- (1) size distribution ---------------------------------------------------
sc = hei.groupby(["orig.ident", "CTstrict"]).agg(cf=("cf", "first"), cells=("cell", "size")).reset_index()
sc["clonal_frequency_in_sample"] = pd.cut(sc.cf, [0, 1, 5, 20, 100, 500], labels=["1", "2-5", "6-20", "21-100", "101-500"])
d1 = (sc.groupby("clonal_frequency_in_sample", observed=False)
        .agg(per_sample_clonotypes=("CTstrict", "size"), cells_in_CD8_clusters=("cells", "sum")).reset_index())
d1["pct_of_clonotypes"] = (100 * d1.per_sample_clonotypes / d1.per_sample_clonotypes.sum()).round(2)
d1["pct_of_cells"] = (100 * d1.cells_in_CD8_clusters / d1.cells_in_CD8_clusters.sum()).round(2)
d1.to_csv(TAB / "Fig2A_clonotype_size_distribution_six_clusters.csv", index=False)
print(d1.to_string(index=False))
print("per-sample clonotypes", len(sc), "| expanded", int((sc.cf > 1).sum()), "| exactly two cells", int((sc.cf == 2).sum()))

# ---- (2) cluster occupancy by clonotype size ---------------------------------
pc = (hei[hei.cf > 1].groupby(["PID", "CTstrict"])
        .agg(cells=("cell", "size"), clusters=("Annotation", "nunique")).reset_index())
pc["cells_in_CD8_clusters"] = pd.cut(pc.cells, [0, 1, 2, 5, 20, 100, 500], labels=["1", "2", "3-5", "6-20", "21-100", "101-500"])
occ = pd.crosstab(pc.cells_in_CD8_clusters, pc.clusters)
occ.columns = [f"n_in_{k}_cluster{'s' if k > 1 else ''}" for k in occ.columns]
occ["n_clonotypes"] = occ.sum(axis=1)
occ["pct_in_more_than_one_cluster"] = (100 * (1 - occ.iloc[:, 0] / occ["n_clonotypes"])).round(1)
occ.loc["All"] = occ.sum(numeric_only=True); occ.loc["All", "pct_in_more_than_one_cluster"] = round(100 * (1 - occ.iloc[-1, 0] / occ.loc["All", "n_clonotypes"]), 1)
occ = occ.reset_index()
occ.to_csv(TAB / "FigS4B_cluster_occupancy_by_clonotype_size.csv", index=False)
print(); print(occ.to_string(index=False))

# ---- (3) HIV-associated database matches by exposure group ----------------------
e = pd.read_csv(META / "epitope_annotation_by_edit_distance.csv.gz", low_memory=False)
e = e.merge(a[["cell", "isCD8", "cf"]], on="cell", how="inner")
first_hiv = lambda s: s.fillna("").str.split(";").str[0].str.contains("HIV", case=False)
rows = []
for cond in ("HEI", "HEU", "HUU"):
    for scope, x in (("six CD8 clusters, all clonotypes", e[(e.Condition == cond) & e.isCD8]),
                     ("six CD8 clusters, expanded clonotypes", e[(e.Condition == cond) & e.isCD8 & (e.cf > 1)])):
        cl = x.drop_duplicates(["PID", "CTstrict"])
        r = {"group": cond, "clonotypes_counted": scope, "participants": cl.PID.nunique(), "n_clonotypes": len(cl)}
        for ed, lab in ((0, "exact"), (1, "one_edit"), (2, "two_edits")):
            h = first_hiv(cl[f"TRB_Epitope.species_ED{ed}"])
            r[f"n_HIV_{lab}"] = int(h.sum()); r[f"pct_HIV_{lab}"] = round(100 * h.mean(), 2) if len(cl) else float("nan")
        rows.append(r)
grp = pd.DataFrame(rows)
grp.to_csv(TAB / "Fig2C_HIV_associated_matches_by_exposure_group.csv", index=False)
print(); print(grp.to_string(index=False))

# ---- (4) CP003 predicted HIV-associated clonotypes in the FACT-seq libraries ----
def chain(ct, which):
    if pd.isna(ct): return None
    part = str(ct).split("_")[0 if which == "TRA" else -1]
    if part in ("NA;NA", "NA"): return None
    genes, nt = part.split(";")[0].split("."), part.split(";")[-1]
    j = next((g for g in genes if g.startswith(which[:2] + which[2] + "J")), None)
    return (genes[0], j, nt)
CODON = {a + b + c: aa for a, row in zip("TCAG", ["FFLLSSSSYY**CC*W", "LLLLPPPPHHQQRRRR", "IIIMTTTTNNKKSSRR", "VVVVAAAADDEEGGGG"])
         for (b, c), aa in zip(((x, y) for x in "TCAG" for y in "TCAG"), row)}
translate = lambda nt: "".join(CODON.get(nt[i:i + 3], "X") for i in range(0, len(nt) - 2, 3))

f = pd.read_csv(META / "cell_metadata_FACTseq.csv.gz", low_memory=False)
u = pd.read_csv(REPO / "Reviewer_Comments" / "Figures" / "Fig3B_UMAP_source_data.csv")
f = f.merge(u[["cell", "resp"]], on="cell", how="left")
f = f[f.participant == "CP003"].copy(); f["TRB"] = f.CTstrict.map(lambda c: chain(c, "TRB")); f["TRA"] = f.CTstrict.map(lambda c: chain(c, "TRA"))
h = e[(e.PID == "CP003") & (e.Condition == "HEI") & (e.cf > 1) & first_hiv(e["TRB_Epitope.species_ED2"])]
out = []
for ct, g in h.groupby("CTstrict"):
    b, al = chain(ct, "TRB"), chain(ct, "TRA")
    m = f[f.TRB.map(lambda x: x == b)]
    out.append({"TRBV": b[0], "TRBJ": b[1], "TRB_CDR3_aa": translate(b[2]), "TRB_CDR3_nt": b[2],
                "TRA": f"{al[0]} {al[1]}" if al else "not recovered",
                "ex_vivo_cells": len(g), "ex_vivo_samples": ";".join(sorted(g["orig.ident"].unique())),
                "database_match_from": "one edit" if isinstance(g["TRB_Epitope.species_ED1"].iloc[0], str) else "two edits",
                "FACTseq_cells_same_TRB": len(m), "FACTseq_libraries": ";".join(sorted(m.Sample.astype(str).unique())),
                "largest_count_in_one_FACTseq_library": int(m.clonalFrequency.max()) if len(m) else 0,
                "FACTseq_HIV_responsive_cells": int((m.resp == True).sum())})
ov = pd.DataFrame(out)
ov.to_csv(TAB / "Fig2C_CP003_HIV_associated_clonotypes_in_FACTseq.csv", index=False)
print(); print(ov.drop(columns=["TRB_CDR3_nt"]).to_string(index=False))
resp_trb = set(f.loc[f.resp == True, "TRB"].dropna())
ex = e[(e.PID == "CP003")].copy(); ex["TRB"] = ex.CTstrict.map(lambda c: chain(c, "TRB")); ex = ex[ex.TRB.map(lambda x: x in resp_trb)]
print(f"reverse comparison: {ex.TRB.nunique()} FACT-responsive TRB sequences found ex vivo in CP003 ({len(ex)} cells); "
      f"with an HIV database match at two edits: {ex[first_hiv(ex['TRB_Epitope.species_ED2'])].TRB.nunique()}")
