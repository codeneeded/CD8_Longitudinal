#!/usr/bin/env python
"""
Score expanded clonotypes against the epitope databases with tcrdist, beta chain only
and paired, for comparison with the Trex call. Thresholds: 36 tdus (beta) and 72 (paired),
reported with a sensitivity sweep.

Out: Projects/Analysis_Exploratory/TCRdist/tcrdist_scored_expanded_clones.csv
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

# Projects folder holding Repositories/, Packages/ and Analysis_Exploratory/.
PROJ = Path(os.environ.get("CD8_PROJECTS", Path(__file__).resolve().parents[4]))

OUT = (PROJ / "Analysis_Exploratory/TCRdist")
# The index must come from the persistent copy built by tcr-explorer-refresh
# under OUT rather than the platformdirs default.
os.environ.setdefault("TCR_EXPLORER_DATA", str(OUT / "tcr_explorer_data"))

import pandas as pd  # noqa: E402
from tcr_explorer import similarity as S  # noqa: E402
from tcr_explorer.data_paths import records_index_path  # noqa: E402

TOP_K = 5
N_PROC = 12


def _na(x):
    return x is None or (isinstance(x, float) and pd.isna(x)) or str(x).strip() in ("", "NA", "nan")


def score_one(rec: dict) -> dict:
    """Score one clonotype beta-only and (when both chains are present) paired."""
    out = dict(
        row_id=rec["row_id"],
        engine_beta=None, dist_beta=None, n_cand_beta=0,
        beta_epitope=None, beta_antigen=None, beta_organism=None,
        engine_paired=None, dist_paired=None, n_cand_paired=0,
        paired_epitope=None, paired_antigen=None, paired_organism=None,
        warn_beta="", warn_paired="",
    )

    # ---- beta-only (directly comparable to Trex) ----
    if not _na(rec["cdr3b"]) and not _na(rec["vb_gene"]):
        jb = "" if _na(rec["jb_gene"]) else str(rec["jb_gene"])
        n, eng, tot, w = S.find_similar_tcrs(
            str(rec["cdr3b"]), str(rec["vb_gene"]), jb,
            species="human", chain="beta", top_k=TOP_K)
        out["engine_beta"] = eng
        out["n_cand_beta"] = tot
        out["warn_beta"] = ";".join(x.code for x in w)
        if n:
            b = n[0]
            out.update(dist_beta=b.distance, beta_epitope=b.epitope_aa,
                       beta_antigen=b.antigen, beta_organism=b.antigen_organism)

    # ---- paired ----
    if (not _na(rec["cdr3a"]) and not _na(rec["va_gene"])
            and not _na(rec["cdr3b"]) and not _na(rec["vb_gene"])):
        n, eng, tot, w = S.find_similar_paired_tcrs(
            str(rec["cdr3a"]), str(rec["va_gene"]),
            str(rec["cdr3b"]), str(rec["vb_gene"]),
            species="human", top_k=TOP_K)
        out["engine_paired"] = eng
        out["n_cand_paired"] = tot
        out["warn_paired"] = ";".join(x.code for x in w)
        if n:
            p = n[0]
            out.update(dist_paired=p.distance, paired_epitope=p.epitope_aa,
                       paired_antigen=p.antigen, paired_organism=p.antigen_organism)
    return out


def main() -> int:
    idx = records_index_path()
    if not idx.exists():
        sys.exit(f"records index missing at {idx}; run tcr-explorer-refresh first")
    print(f"index: {idx}", flush=True)

    clones = pd.read_csv(OUT / "expanded_clones.csv")
    print(f"expanded clonotypes: {len(clones)}", flush=True)
    clones["row_id"] = range(len(clones))

    recs = clones[["row_id", "cdr3a", "va_gene", "cdr3b", "vb_gene", "jb_gene"]].to_dict("records")

    from multiprocessing import Pool
    with Pool(N_PROC) as pool:
        res = []
        for i, r in enumerate(pool.imap_unordered(score_one, recs, chunksize=4), 1):
            res.append(r)
            if i % 100 == 0:
                print(f"  scored {i}/{len(recs)}", flush=True)

    scored = clones.merge(pd.DataFrame(res), on="row_id", how="left")
    scored.to_csv(OUT / "tcrdist_scored_expanded_clones.csv", index=False)
    print(f"\nwrote {OUT / 'tcrdist_scored_expanded_clones.csv'}", flush=True)

    # Engine audit: any BLOSUM fallback must be visible, never hidden.
    print("\nengine_beta:\n", scored.engine_beta.value_counts(dropna=False), flush=True)
    print("\nengine_paired:\n", scored.engine_paired.value_counts(dropna=False), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
