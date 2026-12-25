from __future__ import annotations
__version__ = "2.1.2"
from pathlib import Path
import numpy as np
import pandas as pd
import ccw_core as core

BASELINE_MAJOR = core.BASELINE_HEMOSTATIC_COLUMNS
DAILY_MAJOR = core.HEMOSTATIC_COLUMNS


def any_recorded(frame: pd.DataFrame, columns: list[str]) -> pd.Series:
    existing = [column for column in columns if column in frame]
    if not existing:
        return pd.Series(False, index=frame.index)
    values = frame[existing].apply(pd.to_numeric, errors="coerce").fillna(0)
    return values.gt(0).any(axis=1)


def sic_score(frame: pd.DataFrame) -> pd.Series:
    platelets = core.numeric(frame["plt_min"])
    inr = core.numeric(frame["inr_max"])
    sofa = core.numeric(frame["sofa_at_onset"])
    platelet_score = np.select([platelets.lt(100), platelets.lt(150)], [2, 1], default=0)
    inr_score = np.select([inr.gt(1.4), inr.gt(1.2)], [2, 1], default=0)
    sofa_score = np.select([sofa.ge(2), sofa.eq(1)], [2, 1], default=0)
    return pd.Series(platelet_score + inr_score + sofa_score, index=frame.index)


def recompute_initiation(long: pd.DataFrame) -> pd.DataFrame:
    data = long.sort_values(["stay_key", "day_index"]).copy()
    data["daily_heparin_use"] = core.numeric(data["daily_heparin_use"]).fillna(0).gt(0).astype(int)
    data["previously_started"] = (
        data.groupby("stay_key")["daily_heparin_use"].cummax().shift(fill_value=0)
    )
    first_rows = data.groupby("stay_key").cumcount().eq(0)
    data.loc[first_rows, "previously_started"] = 0
    data["init_today"] = (
        (data["daily_heparin_use"] == 1) & (data["previously_started"] == 0)
    ).astype(int)
    data["at_risk_for_initiation"] = (data["previously_started"] == 0).astype(int)
    first = data.loc[data["init_today"] == 1].groupby("stay_key")["day_index"].min()
    data["init_day"] = data["stay_key"].map(first)
    return data


def prepare_exposure(
    wide: pd.DataFrame, long: pd.DataFrame, mode: str
) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    wide = wide.copy()
    long = long.copy()
    start = core.numeric(wide["time_to_heparin_start_days"])
    stop = core.numeric(wide["time_to_heparin_stop_days"])
    pre_t0_records_n = int(start.lt(0).sum())
    invalid_intervals_n = int((stop < start).fillna(False).sum())
    eligible = pd.Series(True, index=wide.index)
    if mode in {"daily_new_user", "exact_new_user", "exact_valid_new_user"}:
        eligible &= start.isna() | start.ge(0)
    if mode == "exact_valid_new_user":
        eligible &= start.isna() | stop.notna() & stop.ge(start)
    wide = wide.loc[eligible].copy()
    long = long[long["stay_key"].isin(set(wide["stay_key"]))].copy()
    if mode in {"exact_new_user", "exact_valid_new_user"}:
        start = core.numeric(wide["time_to_heparin_start_days"])
        exact_day = np.floor(start.where(start.ge(0)))
        wide["init_day"] = exact_day
        mapping = wide.set_index("stay_key")["init_day"]
        long["init_day"] = long["stay_key"].map(mapping)
        long["daily_heparin_use"] = (
            long["init_day"].notna() & long["day_index"].ge(long["init_day"])
        ).astype(int)
    long = recompute_initiation(long)
    first = long.loc[long["init_today"] == 1].groupby("stay_key")["day_index"].min()
    wide["init_day"] = wide["stay_key"].map(first)
    diagnostics = {
        "pre_t0_records_n": pre_t0_records_n,
        "pre_t0_excluded_n": pre_t0_records_n if mode != "daily_as_recorded" else 0,
        "invalid_interval_records_n": invalid_intervals_n,
        "invalid_interval_excluded_n": (
            invalid_intervals_n if mode == "exact_valid_new_user" else 0
        ),
    }
    return (wide, long, diagnostics)


def restriction_mask(wide: pd.DataFrame, long: pd.DataFrame, restriction: str) -> pd.Series:
    if restriction == "all":
        return pd.Series(True, index=wide.index)
    if restriction == "sic_ge5":
        return sic_score(wide).ge(5)
    if restriction == "platelet_lt100":
        return core.numeric(wide["plt_min"]).lt(100)
    if restriction == "no_baseline_hemostasis":
        baseline_bleeding = core.numeric(wide["outcome_bleeding_event"]).eq(1) & core.numeric(
            wide["days_to_bleeding"]
        ).le(0)
        return ~(any_recorded(wide, BASELINE_MAJOR) | baseline_bleeding)
    if restriction == "no_early_hemostasis":
        baseline = any_recorded(wide, BASELINE_MAJOR)
        daily = long[long["day_index"].isin([0, 1])].copy()
        daily["major"] = any_recorded(daily, DAILY_MAJOR)
        early = daily.groupby("stay_key")["major"].max()
        early_bleeding = core.numeric(wide["outcome_bleeding_event"]).eq(1) & core.numeric(
            wide["days_to_bleeding"]
        ).le(2)
        return ~(baseline | wide["stay_key"].map(early).fillna(False).astype(bool) | early_bleeding)
    if restriction == "hospital_common_support":
        if "hospitalid" not in wide:
            return pd.Series(True, index=wide.index)
        hospital = (
            wide.assign(
                early=core.numeric(wide["init_day"]).lt(2), any_heparin=wide["init_day"].notna()
            )
            .groupby("hospitalid")
            .agg(
                n=("stay_key", "size"),
                early_rate=("early", "mean"),
                any_rate=("any_heparin", "mean"),
            )
        )
        retained = hospital.index[
            hospital["n"].ge(50)
            & hospital["early_rate"].between(0.05, 0.6)
            & hospital["any_rate"].between(0.1, 0.9)
        ]
        return wide["hospitalid"].isin(retained)
    raise ValueError(restriction)


def apply_restriction(
    wide: pd.DataFrame, long: pd.DataFrame, restriction: str
) -> tuple[pd.DataFrame, pd.DataFrame]:
    mask = restriction_mask(wide, long, restriction)
    wide = wide.loc[mask].copy()
    keys = set(wide["stay_key"])
    long = long[long["stay_key"].isin(keys)].copy()
    return (wide, long)
