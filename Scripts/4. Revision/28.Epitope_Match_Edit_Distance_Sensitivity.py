#!/usr/bin/env python3
"""
Predicted antigen specificity of the expanded clonotypes of Figure 2C at exact,
one-edit and two-edit TRB CDR3 matching (Figure 2C uses two edits).

Clonotypes: expanded (clonal frequency > 1) clonotypes of the five longitudinally
sampled HEI participants in the whole-PBMC dataset, as in Figure 2C. The
categories are assigned as in Figure_2.R: a clonotype matching several antigens
takes the first one listed. The two-edit rows reproduce Figure 2C.

In : Analysis/Participant_Level/epitope_annotation_by_edit_distance.csv.gz   (script 24b)
Out: Reviewer_Comments/Tables/Fig2C_epitope_match_by_edit_distance.csv
"""
import sys, pathlib, re
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import pandas as pd
from config_participant_level import META, TAB, LONGITUDINAL

ORDER = ["HIV", "CMV", "EBV", "Influenza", "TB", "Other", "Unknown"]
def category(species):
    if pd.isna(species): return "Unknown"
    s = str(species).split(";")[0]
    if re.search("HIV", s, re.I): return "HIV"
    if re.search("CMV|Cytomegalovirus", s, re.I): return "CMV"
    if re.search("EBV|Epstein", s, re.I): return "EBV"
    if re.search("Influenza", s, re.I): return "Influenza"
    if re.search(r"tuberculosis|M\.tuberculosis|Mtb", s, re.I): return "TB"
    return "Other"

a = pd.read_csv(META / "epitope_annotation_by_edit_distance.csv.gz", low_memory=False)
a = a[(a.Condition == "HEI") & (pd.to_numeric(a.clonalFrequency, errors="coerce") > 1) & a.PID.isin(LONGITUDINAL)]

rows = []
for ed, label in (("ED0", "exact match"), ("ED1", "up to one edit"), ("ED2", "up to two edits (Figure 2C)")):
    col = f"TRB_Epitope.species_{ed}"
    w = a.assign(species=a[col].fillna("Unknown"))[["PID", "CTstrict", "species"]].drop_duplicates()
    assert not w.duplicated(["PID", "CTstrict"]).any(), "a clonotype carries more than one annotation"
    w["category"] = w["species"].where(w["species"] != "Unknown").map(category)
    t = pd.crosstab(w.PID, w.category).reindex(columns=ORDER, fill_value=0)
    t.loc["All five participants"] = t.sum()
    for pid, r in t.iterrows():
        n = int(r.sum())
        rows.append({"matching": label, "participant": pid, "expanded_clonotypes": n,
                     **{f"n_{k}": int(r[k]) for k in ORDER}, "n_any_database_match": n - int(r["Unknown"]),
                     "pct_any_database_match": round(100 * (n - r["Unknown"]) / n, 1),
                     "pct_HIV": round(100 * r["HIV"] / n, 1), "pct_CMV": round(100 * r["CMV"] / n, 1)})
out = pd.DataFrame(rows)
out.to_csv(TAB / "Fig2C_epitope_match_by_edit_distance.csv", index=False)
print(out.to_string(index=False))
