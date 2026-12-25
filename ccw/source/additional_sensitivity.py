from __future__ import annotations
__version__ = "2.1.0"
import math
from pathlib import Path
import numpy as np
import pandas as pd
import ccw_core as core
import _exposure_helpers as sensitivity


def normalize_subtype(value: object) -> str:
    if pd.isna(value):
        return "None"
    text = str(value).upper().replace(" ", "")
    has_ufh = "UFH" in text
    has_lmwh = "LMWH" in text
    if has_ufh and has_lmwh:
        return "UFH+LMWH"
    if has_ufh:
        return "UFH"
    if has_lmwh:
        return "LMWH"
    return "None"


def ppi_dataset(wide: pd.DataFrame, long: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, int]:
    if "daily_ppi_use" not in long:
        raise KeyError("daily_ppi_use")
    start = (
        core.numeric(wide["time_to_ppi_start_days"])
        if "time_to_ppi_start_days" in wide
        else pd.Series(np.nan, index=wide.index)
    )
    eligible = start.isna() | start.ge(0)
    ppi_wide = wide.loc[eligible].copy()
    ppi_long = long[long["stay_key"].isin(set(ppi_wide["stay_key"]))].copy()
    ppi_long["daily_heparin_use"] = (
        core.numeric(ppi_long["daily_ppi_use"]).fillna(0).gt(0).astype(int)
    )
    ppi_long = sensitivity.recompute_initiation(ppi_long)
    first = ppi_long.loc[ppi_long["init_today"].eq(1)].groupby("stay_key")["day_index"].min()
    ppi_wide["init_day"] = ppi_wide["stay_key"].map(first)
    return (ppi_wide, ppi_long, int((~eligible).sum()))


def hr_to_rr(hr: float, rare: bool) -> float:
    if rare:
        return float(hr)
    return float((1 - 0.5 ** math.sqrt(hr)) / (1 - 0.5 ** math.sqrt(1 / hr)))


def evalue_rr(rr: float) -> float:
    strength = rr if rr >= 1 else 1 / rr
    return float(strength + math.sqrt(strength * (strength - 1)))


def evalue_row(
    hr: float, ci_low: float, ci_high: float, mortality_pct: float
) -> tuple[float, float, str]:
    rare = mortality_pct < 15
    point_rr = hr_to_rr(hr, rare)
    point = evalue_rr(point_rr)
    if ci_low <= 1 <= ci_high:
        limit = 1.0
    else:
        closest_hr = ci_high if hr < 1 else ci_low
        limit = evalue_rr(hr_to_rr(closest_hr, rare))
    return (
        point,
        limit,
        "rare-outcome HR approximation" if rare else "common-outcome HR-to-RR conversion",
    )
