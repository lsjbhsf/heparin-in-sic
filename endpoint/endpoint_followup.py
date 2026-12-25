__version__ = "2.1.0"
from pathlib import Path
import argparse
import pandas as pd
import numpy as np


def read(path):
    for enc in ("utf-8-sig", "gb18030"):
        try:
            return pd.read_csv(path, encoding=enc, low_memory=False)
        except UnicodeError:
            continue
    raise ValueError("Invalid encoding")


def key(path):
    return read(path).set_index("stay_id", verify_integrity=True)


def original(root, c):
    suffix = "_all.csv"
    w = key(root / (c + "_patient_level" + suffix))
    day = read(root / (c + "_patient_level_long" + suffix))
    assert not day.duplicated(["stay_id", "day_index"]).any()
    assert set(day.stay_id) == set(w.index)
    return w, day


def course(d, prefix, w):
    a = d.groupby(level=0)[[prefix + "ufh", prefix + "lmwh"]].max().reindex(w.index).fillna(0)
    u = a.iloc[:, 0].eq(1)
    l = a.iloc[:, 1].eq(1)
    return np.select([u & l, u, l], ["LMWH+UFH", "UFH", "LMWH"], default="None")


def clean(root, c, out):
    w, old = original(root, c)
    oldlast = old.groupby("stay_id").day_index.max().reindex(w.index)
    prior = w.time_to_heparin_start_days.lt(0)
    w["eligible_replay"] = (~prior).astype(int)
    w["hospital_status_conflict"] = 0
    w["unknown_status"] = 0
    w["original_days_to_discharge"] = w.days_to_discharge
    w["original_days_to_death"] = w.days_to_death
    w["original_outcome_mort_28d"] = w.outcome_mort_28d
    w["original_outcome_bleeding_event"] = w.outcome_bleeding_event
    od = w.days_to_death.where(w.outcome_mort_28d.eq(1), np.inf)
    ob = w.days_to_bleeding.where(w.outcome_bleeding_event.eq(1), np.inf)
    om = np.minimum(od, w.days_to_discharge).clip(upper=28)
    ot = np.minimum(om, ob)
    f = read(out / (c + "_pg.csv"))
    f["daily_pf_ratio"] = f.daily_pao2_min / (
        f.daily_fio2_max.where(f.daily_fio2_max.gt(0)) / 100
    )
    meta = key(out / (c + "_check.csv")).reindex(w.index)
    for a, b in [
        ("days_to_death", "db_death"),
        ("days_to_discharge", "db_discharge"),
        ("days_to_bleeding", "db_bleed"),
        ("outcome_mort_28d", "db_flag"),
    ]:
        assert np.allclose(w[a], meta[b], equal_nan=True, atol=1e-8, rtol=0)
    w["hospital_status_conflict"] = meta.hospital_status_conflict
    w["hospital_death"] = meta.hospital_death
    if c == "mimic":
        death = meta.signed_death.fillna(meta.signed_discharge).where(meta.hospital_death.eq(1))
        assert not (meta.hospital_death.eq(1) & death.isna()).any()
        w["days_to_discharge"] = death.fillna(meta.signed_discharge)
    else:
        death = meta.signed_death.where(~meta.hospital_death.eq(0))
        death = np.minimum(death, meta.signed_discharge)
        w["unknown_status"] = (
            meta.hospital_death.isna() & death.isna() & meta.signed_discharge.le(28)
        ).astype(int)
        w["days_to_discharge"] = meta.signed_discharge
    w["days_to_death"] = death
    assert w.days_to_discharge.notna().all()
    death = w.days_to_death.fillna(np.inf)
    disc = w.days_to_discharge
    tm = np.minimum(death, disc).clip(upper=28)
    tb = np.minimum(tm, ob)
    em = death.eq(tm)
    eb = ob.eq(tb)
    w["outcome_mort_28d"] = (em & tm.gt(0)).astype(int)
    w["outcome_bleeding_event"] = (eb & tb.gt(0)).astype(int)
    w["nonpositive_followup"] = tm.le(0).astype(int)
    w["bleeding_at_zero"] = tb.le(0).astype(int)
    w["eligible_clean"] = (~prior & tm.gt(0) & w.unknown_status.eq(0)).astype(int)
    w["eligible_bleeding_clean"] = (w.eligible_clean.eq(1) & tb.gt(0)).astype(int)
    w["original_hep_type_sensitive"] = w.hep_type_sensitive
    idx = ["stay_id", "day_index"]
    f = f.set_index(idx, verify_integrity=True)
    old = old.set_index(idx, verify_integrity=True)
    daily = [k for k in old if k.startswith("daily_")]
    rows = []
    checks = []
    for name, horizon, event, oldtime, olde, flag, pre in [
        ("mortality", tm, em, om, od.le(om), "eligible_clean", "any_"),
        ("bleeding", tb, eb, ot, ob.le(ot), "eligible_bleeding_clean", "bleed_"),
    ]:
        last = (np.ceil(horizon.round(10)) - 1).astype(int)
        pairs = pd.MultiIndex.from_product([w.index, range(28)], names=idx)
        pairs = pairs[pairs.get_level_values(1) <= pairs.get_level_values(0).map(last)]
        ids = pairs.get_level_values(0)
        days = pairs.get_level_values(1)
        terminal = days == ids.map(last)
        assert pairs.isin(f.index).all()
        d = f.reindex(pairs)[daily].copy()
        if name == "bleeding":
            d["daily_heparin_use"] = f.bleed_hep
            d["daily_ppi_use"] = f.bleed_ppi
            lagonly = [k for k in daily if k not in ["daily_heparin_use", "daily_ppi_use"]]
            d.loc[terminal & ids.map(eb), lagonly] = old.reindex(pairs)[lagonly].loc[
                terminal & ids.map(eb)
            ]
        d["daily_ufh_use"] = f[pre + "ufh"]
        d["daily_lmwh_use"] = f[pre + "lmwh"]
        w["hep_type_sensitive_" + name] = course(f.reindex(pairs), pre, w)
        d["tstart"] = days
        d["tstop"] = np.minimum(days + 1, ids.map(horizon))
        d["event"] = (terminal & ids.map(event)).astype(int)
        d["competing_death"] = (
            terminal & ids.map(em) & ~ids.map(event) & (name == "bleeding")
        ).astype(int)
        d["live_discharge"] = (
            terminal
            & ~ids.map(em)
            & ~ids.map(event)
            & (ids.map(disc) <= 28)
            & (ids.map(w.unknown_status) == 0)
        ).astype(int)
        d["unknown_disposition"] = (
            terminal & ~ids.map(event) & (ids.map(w.unknown_status) == 1)
        ).astype(int)
        d["day28"] = (
            terminal
            & ~d[["event", "competing_death", "live_discharge", "unknown_disposition"]].any(axis=1)
        ).astype(int)
        assert (d.tstop > d.tstart).all()
        assert (
            d[["event", "competing_death", "live_discharge", "unknown_disposition", "day28"]]
            .sum(axis=1)
            .eq(terminal)
            .all()
        )
        assert (
            d.event.groupby(level=0)
            .sum()
            .reindex(w.index, fill_value=0)
            .eq(event & horizon.gt(0))
            .all()
        )
        assert d.daily_heparin_use.notna().all()
        assert np.array_equal(
            d.daily_heparin_use, d[["daily_ufh_use", "daily_lmwh_use"]].max(axis=1)
        )
        d.to_csv(out / (c + "_" + name + ".csv"))
        overlap = pairs[
            pairs.isin(old.index)
            & (days + 1 <= ids.map(ot) + 1e-9)
            & (days + 1 <= ids.map(horizon) + 1e-9)
        ]
        for col in daily:
            a = old[col].reindex(overlap)
            v = d[col].reindex(overlap)
            checks.append(
                dict(
                    endpoint=name,
                    field=col,
                    n=len(a),
                    different=int((~np.isclose(a, v, equal_nan=True)).sum()),
                )
            )
        oldvalid = olde & (np.floor(oldtime.clip(upper=27)) <= oldlast)
        late = event & horizon.gt(0) & (last > oldlast)
        for tag, inc in [
            ("original_eligibility", ~prior),
            ("revised", w[flag].eq(1)),
        ]:

            def count(mask):
                return int((inc & mask).sum())

            rows.append(
                dict(
                    cohort=c,
                    endpoint=name,
                    group=tag,
                    patients=int(inc.sum()),
                    zero_or_negative=count(horizon.le(0)),
                    unknown_hospital=count(w.unknown_status.eq(1)),
                    conflict=count(w.hospital_status_conflict.eq(1)),
                    original_days=int((oldlast[inc] + 1).sum()),
                    corrected_days=int(((last[inc] + 1).clip(lower=0)).sum()),
                    patients_needing_more_days=count(last > oldlast),
                    patients_needing_more_days_after_bleed=count((last > oldlast) & ob.lt(tm)),
                    additional_days_after_bleed=int(
                        ((last - oldlast).clip(lower=0) * inc * ob.lt(tm)).sum()
                    ),
                    original_events=count(oldvalid),
                    corrected_events=count(event & horizon.gt(0)),
                    events_on_missing_days=count(late),
                    death_after_bleed=count(em & ob.lt(tm) & tm.gt(0)),
                    event_and_death_same_instant=count(em & eb & ob.eq(tm)),
                    original_late_death_clocks=count(
                        od.gt(w.original_days_to_discharge + 1e-8)
                        & w.original_outcome_mort_28d.eq(1)
                    ),
                )
            )
    w["hep_type_sensitive"] = w.hep_type_sensitive_mortality
    w.to_csv(out / (c + "_wide.csv"))
    pd.DataFrame(rows).to_csv(out.parent / (c + "_final_audit.csv"), index=False)
    pd.DataFrame(checks).to_csv(out.parent / (c + "_final_concordance.csv"), index=False)
    print(
        pd.DataFrame(rows)[
            ["cohort", "endpoint", "group", "patients", "corrected_days", "corrected_events"]
        ].to_string(index=False)
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("root", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--cohorts", nargs="+", choices=["mimic", "eicu"], default=["mimic", "eicu"])
    a = ap.parse_args()
    for c in a.cohorts:
        clean(a.root, c, a.out)
