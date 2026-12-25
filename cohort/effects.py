__version__ = "2.1.0"
import sys, json
from pathlib import Path
import pandas as pd, numpy as np
from threadpoolctl import threadpool_limits

sys.path.insert(0, sys.argv[1])
import revised_ccw as cc

root = Path(sys.argv[2])
P = Path("private")


def read(p):
    return pd.read_csv(p, low_memory=False)


def wide(p):
    return read(p).set_index("stay_id", verify_integrity=True)


def calc(n, y, label, wp, lp, ids=None, flags=None):
    pred = pd.DataFrame(
        columns=[
            "cohort",
            "stay_id",
            "predicted_class",
            "prob_class_1",
            "prob_class_2",
            "prob_class_3",
        ]
    )
    w, l = cc.core.load_cohort(
        {"mimic": "MIMIC-IV", "eicu": "eICU"}[n], dict(wide=wp, long=lp), pred
    )
    w = w[w["eligible_clean" if y == "mortality" else "eligible_bleeding_clean"] == 1].copy()
    if ids is not None:
        w = w[w.stay_id.isin(ids)].copy()
    l = l[l.stay_id.isin(w.stay_id)].copy()
    if flags is not None:
        for col in ["vent_use_baseline", "vaso_use_baseline"]:
            for tab in (w, l):
                tab[col] = np.maximum(tab[col], tab.stay_id.map(flags[col]))
    w, l = cc.add_events(w, l, y)
    a, _ = cc.probabilities(l, cc.core.SCHEMES[1])
    z = cc.core.trim_weights(cc.clone(a, 5), 0.05, 0.95)[0]
    return dict(
        cohort=n,
        outcome=y,
        analysis=label,
        n=len(w),
        deaths_or_bleeds=int(w.observed.sum()),
        early=int(w.init_day.lt(5).sum()),
        vent=w.vent_use_baseline.mean(),
        vaso=w.vaso_use_baseline.mean(),
        **cc.core.fit_effect(z)
    )


def derive(tag):
    n = tag.split("_")[0]
    m = n == "mimic"
    raw = read(P / (tag + ".csv"))
    data = {
        k: pd.DataFrame.from_records(map(json.loads, g.payload)).set_index("stay_id")
        for k, g in raw.groupby("kind")
    }
    a = data[1]
    assert a.index.is_unique
    steps = dict(first_qualifying=len(a))
    for v in [
        "prior_heparin",
        "drug_hx_rx_pre_t0",
        "dic_icd",
        "chronic_bleed_icd",
        "cirrhosis",
        "esrd_icd",
    ]:
        a = a[a["excl_" + v] == 0].copy()
        steps[v] = len(a)
    orig = wide(root / (n + "_wide.csv"))
    steps["remaining_after_prior_time"] = sum(~a.time_to_heparin_start_days.lt(0))
    pd.DataFrame([steps]).to_csv(tag + "_steps.csv", index=False)
    if tag.endswith("flow"):
        print("Difference in IDs", len(a.index.symmetric_difference(orig.index)))
        assert set(a.index) == set(orig.index)
        return
    f = data[2].reset_index()
    q = data[3].reindex(a.index)
    assert set(f.stay_id) == set(a.index) and q.signed_discharge.notna().all()
    assert not f.duplicated(["stay_id", "day_index"]).any()
    f["daily_pf_ratio"] = f.daily_pao2_min / (f.daily_fio2_max.where(f.daily_fio2_max.gt(0)) / 100)
    if m:
        death = q.signed_death.fillna(q.signed_discharge).where(q.hospital_death.eq(1))
        disc = death.fillna(q.signed_discharge)
        unknown = pd.Series(False, index=q.index)
    else:
        death = np.minimum(q.signed_death.where(~q.hospital_death.eq(0)), q.signed_discharge)
        disc = q.signed_discharge
        unknown = q.hospital_death.isna() & death.isna() & disc.le(28)
    a["days_to_death"] = death
    a["days_to_discharge"] = disc
    death = death.fillna(np.inf)
    bleed = a.days_to_bleeding.where(a.outcome_bleeding_event == 1, np.inf)
    tm = np.minimum(death, disc).clip(upper=28)
    tb = np.minimum(bleed, tm)
    em = death.eq(tm)
    eb = bleed.eq(tb)
    a["outcome_mort_28d"] = (em & tm.gt(0)).astype(int)
    a["outcome_bleeding_event"] = (eb & tb.gt(0)).astype(int)
    a["eligible_clean"] = (~a.time_to_heparin_start_days.lt(0) & tm.gt(0) & ~unknown).astype(int)
    a["eligible_bleeding_clean"] = (a.eligible_clean.eq(1) & tb.gt(0)).astype(int)
    wp = P / (tag + "_wide.csv")
    a.to_csv(wp)
    w = a[a.eligible_clean == 1]
    old = orig[orig.eligible_clean == 1]
    over = w.index.intersection(old.index)
    delta = (
        (
            pd.to_datetime(w.t0.loc[over], format="mixed")
            - pd.to_datetime(old.t0.loc[over], format="mixed")
        ).dt.total_seconds()
        / 3600
        if m
        else (w.t0.loc[over] - old.t0.loc[over]) / 60
    )
    pd.DataFrame(
        [
            dict(
                old_n=len(old),
                new_n=len(w),
                shared_stays=len(over),
                shared_people=len(set(w.patient_id) & set(old.patient_id)),
                same_t0=sum(delta == 0),
                earlier=sum(delta < 0),
                later=sum(delta > 0),
                delay_q25=delta[delta > 0].quantile(0.25),
                delay_median=delta[delta > 0].median(),
                delay_q75=delta[delta > 0].quantile(0.75),
            )
        ]
    ).to_csv(tag + "_overlap.csv", index=False)
    rows = []
    for y, t, event in [("mortality", tm, em), ("bleeding", tb, eb)]:
        last = np.ceil(t.round(10)) - 1
        d = f[f.day_index <= f.stay_id.map(last)].copy()
        ids = d.stay_id
        assert (
            d.groupby("stay_id")
            .size()
            .eq((last + 1).clip(lower=0).reindex(ids.unique()).sort_index())
            .all()
        )
        end = d.day_index.eq(ids.map(last))
        d["event"] = (end & ids.map(event)).astype(int)
        d["competing_death"] = (end & ids.map(em) & ~ids.map(event)).astype(int)
        d["live_discharge"] = (
            end & ~ids.map(em) & ~ids.map(event) & ids.map(disc).le(28) & ~ids.map(unknown)
        ).astype(int)
        d["tstart"] = d.day_index
        d["tstop"] = np.minimum(d.day_index + 1, ids.map(t))
        if y == "bleeding":
            d["daily_heparin_use"] = d.bleed_hep
            d["daily_ppi_use"] = d.bleed_ppi
            d.loc[
                end & ids.map(eb),
                [
                    k
                    for k in d
                    if k.startswith("daily_") and k not in ["daily_heparin_use", "daily_ppi_use"]
                ],
            ] = np.nan
        lp = P / (tag + "_" + y + ".csv")
        d.to_csv(lp, index=False)
        rows.append(calc(n, y, tag, wp, lp))
        pd.DataFrame(rows).to_csv(tag + "_effects.csv", index=False)


def capture():
    rows = []
    for n in ["mimic", "eicu"]:
        x = wide(P / (n + ("_capture_all.csv" if n == "eicu" else "_capture.csv")))
        if n == "eicu":
            z = wide(P / "sepsis.csv")
            x["sepsis_hours"] = z.sepsis_onset_offset / 60
            x["infection_hours"] = z.infection_onset_offset / 60
            r = read(P / "ref.csv")
            past = r[r.event_offset <= r.stay_id.map(x.t0)].groupby("stay_id").sofa_24hours.min()
            keep = (
                (x.diag_time <= x.t0)
                & (x.infection_hours <= x.sic_hours)
                & (x.sepsis_hours <= x.sic_hours)
                & z.baseline_score.reindex(x.index).eq(past.reindex(x.index).fillna(0))
            )
            extra = pd.DataFrame(
                dict(
                    vent_use_baseline=x.rc_vent.eq("t").astype(int),
                    vaso_use_baseline=x.inf_vaso.eq("t").astype(int),
                )
            )
        for y in ["mortality", "bleeding"]:
            args = (root / (n + "_wide.csv"), root / (n + "_" + y + ".csv"))
            for label, ok in [
                ("check", x.sic_hours.notna()),
                (
                    "sepsis_by_t0",
                    (x.sepsis_hours <= x.sic_hours) & (x.infection_hours <= x.sic_hours),
                ),
                ("after_icu", x.sic_hours >= 0),
            ]:
                rows.append(calc(n, y, label, *args, x.index[ok]))
            if n == "eicu":
                rows.append(calc(n, y, "earlier_evidence", *args, x.index[keep]))
                rows.append(calc(n, y, "expanded_baseline_support", *args, flags=extra))
            pd.DataFrame(rows).to_csv("capture_effects.csv", index=False)


if __name__ == "__main__":
    with threadpool_limits(1):
        for tag in sys.argv[3:]:
            if tag == "capture":
                capture()
            else:
                derive(tag)
