"""Paths and sample facts shared by the participant-level statistics scripts (25-28).

CD8_BASE       repository root (default: two folders above this file)
CD8_REV_META   folder holding the metadata written by 24.Export_Cell_Metadata.R
CD8_REV_TABLES folder the result tables are written to
"""
import os
import pathlib

REPO = pathlib.Path(os.environ.get("CD8_BASE") or pathlib.Path(__file__).resolve().parents[2])
META = pathlib.Path(os.environ.get("CD8_REV_META") or REPO / "Analysis" / "Participant_Level")
TAB = pathlib.Path(os.environ.get("CD8_REV_TABLES") or REPO / "Reviewer_Comments" / "Tables")
TAB.mkdir(parents=True, exist_ok=True)

GROUP = {"PreART_Entry": "Pre-ART", "PostART_Suppressed": "Suppressed", "PostART_Unsuppressed": "Unsuppressed"}
LONGITUDINAL = ["CP003", "CP006", "CP013", "CP018", "CP020"]

# Plasma HIV RNA (copies/mL) at the sampled visit, from the clinical record, as
# listed in Supplementary Table S1. The saved objects hold a different value for
# these four samples, so the participant-level statistics take the clinical one.
VIRAL_LOAD_TABLE_S1 = {"CP003_12m": 416199, "CP003_24m": 921709, "CP018_42m": 57, "CP020_12m": 10000000}
