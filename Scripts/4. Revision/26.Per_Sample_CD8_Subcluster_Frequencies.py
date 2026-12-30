#!/usr/bin/env python3
"""
Within-sample frequency of each CD8 sub-cluster (Figure 4A populations; naive
branch populations of Figure 5B) as a percentage of the sample's CD8 T cells,
compared between ART groups with the sample as the unit.

In : Analysis/Participant_Level/cell_metadata_CD8_HEI.csv.gz   (script 24)
Out: Reviewer_Comments/Tables/Fig5B_per_sample_subcluster_frequencies.csv
     Reviewer_Comments/Tables/Fig5B_per_sample_subcluster_tests.csv
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import numpy as np
import pandas as pd
from scipy import stats
from config_participant_level import META, TAB, GROUP, LONGITUDINAL

m = pd.read_csv(META / "cell_metadata_CD8_HEI.csv.gz", low_memory=False)
m["group"] = m["Timepoint_Group"].map(GROUP)
counts = pd.crosstab(m["orig.ident"], m["CD8_Annotation"])
pct = 100 * counts.div(counts.sum(axis=1), axis=0)
info = m.groupby("orig.ident").agg(participant=("PID", "first"), group=("group", "first"), n_CD8_cells=("cell", "size"))
freq = info.join(pct).reset_index().rename(columns={"orig.ident": "sample"}).sort_values(["group", "participant", "sample"])
freq.round(2).to_csv(TAB / "Fig5B_per_sample_subcluster_frequencies.csv", index=False)

mw = lambda a, b: stats.mannwhitneyu(a, b, alternative="two-sided").pvalue
pooled = 100 * pd.crosstab(m["CD8_Annotation"], m["group"], normalize="index")
lon = freq[freq.participant.isin(LONGITUDINAL)].assign(phase=lambda x: np.where(x.group == "Pre-ART", "pre", "post"))
rows = []
for cl in counts.columns:
    pre, sup, uns = (freq.loc[freq.group == g, cl] for g in ("Pre-ART", "Suppressed", "Unsuppressed"))
    pw = lon.groupby(["participant", "phase"])[cl].mean().unstack("phase")
    rows.append({"cluster": cl,
                 "median_pct_pre_ART": pre.median(), "median_pct_suppressed": sup.median(), "median_pct_unsuppressed": uns.median(),
                 "Kruskal_Wallis_p": stats.kruskal(pre, sup, uns).pvalue,
                 "pre_ART_vs_post_ART_p": mw(pre, pd.concat([sup, uns])), "suppressed_vs_unsuppressed_p": mw(sup, uns),
                 "n_longitudinal_participants_higher_post_ART": int((pw["post"] > pw["pre"]).sum()),
                 "n_longitudinal_participants_lower_post_ART": int((pw["post"] < pw["pre"]).sum()),
                 "pooled_pct_of_cluster_pre_ART": pooled.loc[cl, "Pre-ART"],
                 "pooled_pct_of_cluster_suppressed": pooled.loc[cl, "Suppressed"],
                 "pooled_pct_of_cluster_unsuppressed": pooled.loc[cl, "Unsuppressed"]})
tests = pd.DataFrame(rows)
tests.round(4).to_csv(TAB / "Fig5B_per_sample_subcluster_tests.csv", index=False)
print("samples per group:", freq.group.value_counts().to_dict()); print(tests.round(3).to_string(index=False))
