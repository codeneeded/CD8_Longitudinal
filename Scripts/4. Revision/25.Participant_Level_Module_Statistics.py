#!/usr/bin/env python3
"""
Participant-level statistics for the module-score comparisons of Figure 4F /
Table 3 and for the exhaustion - viral load association of Figure 5F.
Viral load is the value at the sampled visit as listed in Supplementary Table S1.

Table 3 and Figure 4F test cells. Cells of one sample are not independent, so
the same comparisons are repeated here with (1) the sample as the unit - the
mean score of expanded effector cells in each sample, Mann-Whitney test - and
(2) a linear mixed model on cells with cluster as a fixed effect and participant
and sample as random effects.

Cells: every cell in ModuleScores_per_cell.csv, i.e. expanded cells (clonal
frequency > 1) of the four effector populations used in Figure 5D-F.

In : Analysis/CD8_subset/10_module_scores/ModuleScores_per_cell.csv
     Analysis/Participant_Level/cell_metadata_CD8_HEI.csv.gz   (script 24)
Out: Reviewer_Comments/Tables/Table3_per_sample_module_scores.csv
     Reviewer_Comments/Tables/Table3_per_sample_module_tests.csv
     Reviewer_Comments/Tables/Fig5F_exhaustion_viral_load_participant_level.csv
     Reviewer_Comments/Tables/Module_scores_vs_viral_load_per_sample.csv
"""
import sys, pathlib, warnings
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
from config_participant_level import REPO, META, TAB, GROUP, VIRAL_LOAD_TABLE_S1

warnings.filterwarnings("ignore")
MODULES = {"Exhaustion": "Exhaustion", "Stemness": "Stemness / naive", "TypeI_IFN_Memory": "Type I IFN memory"}
MIN_CELLS = 10          # a sample needs this many expanded effector cells to enter the sample-level tests

ms = pd.read_csv(REPO / "Analysis" / "CD8_subset" / "10_module_scores" / "ModuleScores_per_cell.csv")
ms = ms.rename(columns={ms.columns[0]: "cell"})
meta = pd.read_csv(META / "cell_metadata_CD8_HEI.csv.gz", low_memory=False)
d = ms.merge(meta[["cell", "orig.ident", "PID", "Viral_Load_num"]], on="cell", how="left", validate="one_to_one")
assert d["orig.ident"].notna().all(), "module-score cells missing from the metadata export"
# viral load at the sampled visit as in Supplementary Table S1 (clinical record)
d["Viral_Load_num"] = d["orig.ident"].map(VIRAL_LOAD_TABLE_S1).fillna(d["Viral_Load_num"])
d["group"] = d["Timepoint_Group"].map(GROUP)
d = d.rename(columns={"orig.ident": "sample", "PID": "participant", "CD8_Annotation": "cluster"})

# ---- per-sample means -------------------------------------------------------
ps = (d.groupby(["sample", "participant", "group"])
        .agg(viral_load=("Viral_Load_num", "first"), n_expanded_effector_cells=("cell", "size"),
             **{f"mean_{m}": (m, "mean") for m in MODULES},
             pct_cells_TypeI_IFN_Memory_above_0=("TypeI_IFN_Memory", lambda v: 100 * (v > 0).mean()))
        .reset_index())
ps["in_sample_level_tests"] = ps["n_expanded_effector_cells"] >= MIN_CELLS
ps = ps.sort_values(["group", "participant", "sample"])
ps.round(4).to_csv(TAB / "Table3_per_sample_module_scores.csv", index=False)

# ---- tests ------------------------------------------------------------------
def mixed(module, reference):
    x = d.copy()
    x["group"] = pd.Categorical(x["group"], categories=[reference] + [g for g in GROUP.values() if g != reference])
    fit = smf.mixedlm(f"{module} ~ group + cluster", x, groups=x["participant"], re_formula="1",
                      vc_formula={"sample": "0 + sample"}).fit(reml=True, method="lbfgs")
    return fit.params, fit.pvalues

rows = []
use = ps[ps["in_sample_level_tests"]]
for module, label in MODULES.items():
    fits = {ref: mixed(module, ref) for ref in ("Unsuppressed", "Pre-ART")}
    for g1, g2 in (("Suppressed", "Unsuppressed"), ("Suppressed", "Pre-ART"), ("Unsuppressed", "Pre-ART")):
        a = use.loc[use.group == g1, f"mean_{module}"]; b = use.loc[use.group == g2, f"mean_{module}"]
        params, pvals = fits[g2]
        key = f"group[T.{g1}]"
        rows.append({"module": label, "comparison": f"{g1} vs {g2}", "n_samples_first": len(a), "n_samples_second": len(b),
                     "median_of_sample_means_first": a.median(), "median_of_sample_means_second": b.median(),
                     "sample_level_Mann_Whitney_p": stats.mannwhitneyu(a, b, alternative="two-sided").pvalue,
                     "mixed_model_difference": params[key], "mixed_model_p": pvals[key]})
tests = pd.DataFrame(rows)
tests.round(4).to_csv(TAB / "Table3_per_sample_module_tests.csv", index=False)
print(ps.round(3).to_string(index=False)); print(); print(tests.round(4).to_string(index=False))

# ---- exhaustion vs viral load (Figure 5F) -----------------------------------
v = ps.copy(); v["log10_VL"] = np.log10(v["viral_load"])
def spearman(x, label, note=""):
    r = stats.spearmanr(x["log10_VL"], x["mean_Exhaustion"])
    return {"analysis": label, "statistic": "Spearman rho", "estimate": r.statistic, "p": r.pvalue,
            "n_samples": len(x), "n_participants": x["participant"].nunique(), "note": note}
out = [spearman(v, "All samples (Figure 5F)"),
       spearman(v[v.group != "Pre-ART"], "Post-ART samples only"),
       spearman(v[v.group == "Pre-ART"], "Pre-ART samples only")]
pm = v.groupby("participant")[["log10_VL", "mean_Exhaustion"]].mean().reset_index()
out.append(spearman(pm, "One value per participant (mean of its samples)"))
rep = v[v.groupby("participant")["sample"].transform("size") >= 2]
x = rep["log10_VL"] - rep.groupby("participant")["log10_VL"].transform("mean")
y = rep["mean_Exhaustion"] - rep.groupby("participant")["mean_Exhaustion"].transform("mean")
k, n = rep["participant"].nunique(), len(rep); r = np.corrcoef(x, y)[0, 1]; df = n - k - 1
out.append({"analysis": "Within participants (repeated-measures correlation)", "statistic": "r", "estimate": r,
            "p": 2 * stats.t.sf(abs(r * np.sqrt(df / (1 - r ** 2))), df), "n_samples": n, "n_participants": k,
            "note": f"participants with two or more samples; {df} degrees of freedom"})
fit = smf.mixedlm("mean_Exhaustion ~ log10_VL", v, groups=v["participant"]).fit(reml=True)
out.append({"analysis": "Mixed model, participant random intercept", "statistic": "slope per log10 copies/mL",
            "estimate": fit.params["log10_VL"], "p": fit.pvalues["log10_VL"], "n_samples": len(v),
            "n_participants": v["participant"].nunique(), "note": ""})
vl = pd.DataFrame(out)
vl.round(5).to_csv(TAB / "Fig5F_exhaustion_viral_load_participant_level.csv", index=False)
print(); print(vl.round(4).to_string(index=False))

# ---- every module against viral load, all samples ----------------------------
# The seven modules of Table 1, with Benjamini-Hochberg adjustment across them
# (the adjusted p-value quoted for Figure 5F).
ALL_MODULES = [m for m in ("Exhaustion", "Stemness", "Cytotoxicity", "Stress_IFN", "TypeI_IFN_Memory",
                           "Inflammatory_Chemokines", "Terminal_Differentiation") if m in d.columns]
sm = d.groupby("sample")[ALL_MODULES].mean().join(v.set_index("sample")["log10_VL"])
mv = []
for module in ALL_MODULES:
    r = stats.spearmanr(sm["log10_VL"], sm[module])
    mv.append({"module": module, "Spearman_rho": r.statistic, "p": r.pvalue, "n_samples": len(sm),
               "n_participants": v["participant"].nunique()})
mv = pd.DataFrame(mv)
mv["p_adj_BH"] = multipletests(mv["p"], method="fdr_bh")[1]
mv.round(4).to_csv(TAB / "Module_scores_vs_viral_load_per_sample.csv", index=False)
print(); print(mv.round(4).to_string(index=False))
