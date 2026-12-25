__version__ = "2.1.1"
from pathlib import Path
import argparse, io, subprocess, sys
import pandas as pd
import numpy as np
from threadpoolctl import threadpool_limits


def query(sql, db):
    command = ["psql", "-X", "-w", "-q", "-h", "localhost", "-v", "ON_ERROR_STOP=1", "-d", db]
    src = (
        "BEGIN READ ONLY; SET LOCAL jit=off; SET LOCAL work_mem='128MB'; COPY ("
        + sql
        + ") TO STDOUT WITH CSV HEADER; COMMIT;"
    )
    v = subprocess.run(command, input=src.encode(), stdout=subprocess.PIPE, check=True)
    return pd.read_csv(io.BytesIO(v.stdout))


def clock_table(cohort, ids, times):
    def stamp(i):
        val = times.loc[i]
        if pd.isna(val):
            raise ValueError("Missing index time")
        if cohort == "mimic":
            return "TIMESTAMP '" + pd.Timestamp(val).strftime("%Y-%m-%d %H:%M:%S.%f") + "'"
        return str(int(val))

    pairs = ",".join("(%d,%s)" % (int(i), stamp(i)) for i in ids)
    return "(SELECT * FROM (VALUES " + pairs + ") AS a(stay_id,t0))"


def signals(cohort, db, ids, times):
    base = clock_table(cohort, ids, times)
    if cohort == "mimic":
        sql = f"""WITH s AS MATERIALIZED (
        SELECT b.stay_id,b.t0,i.subject_id FROM {base} b JOIN mimiciv_icu.icustays i USING(stay_id)),
        red AS (SELECT s.stay_id,extract(epoch from e.starttime-s.t0) AS sec,
        sum(e.amount/300.0) OVER (PARTITION BY s.stay_id ORDER BY extract(epoch from e.starttime)
        RANGE BETWEEN 86400 PRECEDING AND CURRENT ROW) AS units
        FROM s JOIN mimiciv_icu.inputevents e ON e.stay_id=s.stay_id
        WHERE e.itemid IN (225168,227070) AND e.amount>0 AND e.statusdescription!='Rewritten'
        AND e.starttime BETWEEN s.t0 AND s.t0+interval '28 days'),
        p AS (SELECT stay_id,sec FROM red WHERE units>=2),
        hb AS (SELECT s.stay_id,extract(epoch from l.charttime-s.t0) AS sec,l.valuenum AS val
        FROM s JOIN mimiciv_hosp.labevents l ON s.subject_id=l.subject_id
        WHERE l.itemid IN (51222,50811) AND l.valuenum IS NOT NULL AND l.charttime BETWEEN s.t0 AND s.t0+interval '28 days')"""
    else:
        sql = f"""WITH s AS MATERIALIZED {base},
        p AS (SELECT s.stay_id,60.0*(t.treatmentoffset-s.t0) AS sec FROM s JOIN public.treatment t ON t.patientunitstayid=s.stay_id
        WHERE (lower(t.treatmentstring) LIKE '%packed red blood cells%' OR lower(t.treatmentstring) LIKE '%prbc%')
        AND t.treatmentoffset BETWEEN s.t0 AND s.t0+40320),
        hb AS (SELECT s.stay_id,60.0*(l.chartoffset-s.t0) AS sec,l.hemoglobin AS val
        FROM s JOIN public.pivoted_lab l ON l.patientunitstayid=s.stay_id
        WHERE l.hemoglobin IS NOT NULL AND l.chartoffset BETWEEN s.t0 AND s.t0+40320)"""
    return query(
        sql
        + """,h AS (SELECT stay_id,sec FROM (SELECT stay_id,sec,val,
        max(val) OVER (PARTITION BY stay_id ORDER BY sec RANGE BETWEEN 86400 PRECEDING AND CURRENT ROW) AS peak FROM hb) v
        WHERE peak-val>=2)
        SELECT p.stay_id,min(p.sec) AS first_p,min(h.sec) AS first_h,
        min(greatest(p.sec,h.sec)) FILTER (WHERE abs(p.sec-h.sec)<=86400) AS paired
        FROM p JOIN h USING(stay_id) GROUP BY p.stay_id""",
        db,
    )


def get_signals(cohort, db, data):
    w = pd.read_csv(data / (cohort + "_wide.csv")).set_index("stay_id")
    w = w[w.eligible_bleeding_clean.eq(1)]
    target = w[w.outcome_bleeding_event.eq(1)]
    v = signals(cohort, db, target.index, target.t0).set_index("stay_id").reindex(target.index)
    assert v[["first_p", "first_h"]].notna().all().all()
    np.testing.assert_allclose(
        v[["first_p", "first_h"]].max(axis=1),
        target.days_to_bleeding * 86400,
        atol=1e-3,
        rtol=0,
    )
    end = pd.read_csv(data / (cohort + "_mortality.csv")).groupby("stay_id").tstop.max()
    v["event_time"] = (v.paired / 86400).where(v.paired <= end.reindex(v.index) * 86400 + 1e-5)
    print(
        cohort,
        "archived",
        len(v),
        "paired",
        v.event_time.count(),
        "later pairs",
        sum(v.event_time > target.days_to_bleeding + 1e-8),
        flush=True,
    )
    return v


def timed_use(cohort, db, ep, subset, times):
    if subset.empty:
        return {}
    values = ",".join(
        "(%d,%d,%.6f)" % (r.stay_id, r.day_index, r.tstop * 86400) for r in subset.itertuples()
    )
    src = (ep / (cohort + "_followup.sql")).read_text(encoding="utf-8-sig")
    meds = src.split("tte_medications_detail AS MATERIALIZED (", 1)[1].split(
        "),\nendpoint_clock AS MATERIALIZED", 1
    )[0]
    if cohort == "mimic":
        fields = "i.hadm_id,b.t0+v.d*interval '1 day' as begin_at,b.t0+v.sec*interval '1 second' as stop_at"
        extra = " JOIN mimiciv_icu.icustays i ON b.stay_id=i.stay_id"
    else:
        fields = "b.t0+1440*v.d as begin_at,b.t0+v.sec/60 as stop_at"
        extra = ""
    base = clock_table(cohort, subset.stay_id, times)
    sql = f"""WITH v(stay_id,d,sec) AS (VALUES {values}),
        tmp_sic_base AS MATERIALIZED (SELECT b.stay_id,{fields} FROM {base} b JOIN v USING(stay_id) {extra}),
        medications AS MATERIALIZED ({meds})
        SELECT s.stay_id, max(case when m.starttime<s.stop_at and m.endtime>s.begin_at and m.med_type in ('UFH','LMWH') then 1 else 0 end) as used
        FROM tmp_sic_base s LEFT JOIN medications m USING(stay_id) GROUP BY s.stay_id"""
    result = query(sql, db)
    assert len(result) == len(subset)
    return result.set_index("stay_id").used.to_dict()


def run(c, db, data, pred, ep, cc, out, v):
    name = {"mimic": "MIMIC-IV", "eicu": "eICU"}[c]
    w, l = cc.core.load_cohort(
        name,
        dict(wide=data / (c + "_wide.csv"), long=data / (c + "_mortality.csv")),
        pd.read_csv(pred),
    )
    w = w[w.eligible_bleeding_clean.eq(1)].copy()
    z = l[l.stay_key.isin(w.stay_key)].copy()
    z["daily_heparin_use"] = z.daily_heparin_use.astype("int64")
    z["pair"] = z.stay_id.map(v.event_time)
    z = z[z.pair.isna() | z.day_index.lt(z.pair.round(10))].copy()
    hit = z.pair.notna() & z.day_index.eq(np.ceil(z.pair.round(10)) - 1)
    z["competing_death"] = (z.event.eq(1) & ~hit).astype(int)
    z["event"] = hit.astype(int)
    z.loc[hit, ["live_discharge", "day28"]] = 0
    z.loc[hit, "tstop"] = z.loc[hit, "pair"]
    assert set(v.index) == set(w.loc[w.outcome_bleeding_event.eq(1), "stay_id"])
    assert hit.sum() == v.event_time.count() and (z.tstop > z.day_index).all()
    old = pd.read_csv(data / (c + "_bleeding.csv"))
    old = old[old.event.eq(1)].set_index("stay_id")
    unchanged = hit & np.isclose(z.tstop, z.stay_id.map(old.tstop), rtol=0, atol=1e-9)
    z.loc[unchanged, "daily_heparin_use"] = z.loc[unchanged, "stay_id"].map(old.daily_heparin_use)
    for col in cc.core.SCHEMES[1].time_varying:
        if col in old and col in z:
            z.loc[unchanged, col] = z.loc[unchanged, "stay_id"].map(old[col])
    check = hit & ~unchanged & z.daily_heparin_use.eq(1)
    clock = pd.read_csv(data / (c + "_wide.csv"), usecols=["stay_id", "t0"])
    selected = timed_use(c, db, ep, z[check], clock.set_index("stay_id").t0)
    if selected:
        z.loc[check, "daily_heparin_use"] = z.loc[check, "stay_id"].map(selected)
    assert z.daily_heparin_use.notna().all()
    z = cc.exposure.recompute_initiation(z)
    w["init_day"] = w.stay_key.map(z.groupby("stay_key").init_day.first())
    w, z = cc.add_events(w, z, "bleeding")
    assert int(z[["event", "competing_death", "live_discharge", "day28"]].sum().sum()) == len(w)
    with threadpool_limits(1):
        a, _ = cc.probabilities(z, cc.core.SCHEMES[1])
        clones = cc.core.trim_weights(cc.clone(a, 5), 0.05, 0.95)[0]
        rows = []
        for p in [0, 1, 2, 3]:
            pat = w if not p else w[w.predicted_class.eq(p)]
            sub = clones if not p else clones[clones.predicted_class.eq(p)]
            events = sub.loc[sub.event.eq(1), "stay_key"]
            rows.append(
                dict(
                    cohort=name,
                    pattern=p,
                    n=len(pat),
                    observed=pat.observed.sum(),
                    unique_retained=events.nunique(),
                    shared_events=len(events) - events.nunique(),
                    early=pat.init_day.lt(5).sum(),
                    **cc.core.fit_effect(sub),
                )
            )
    out.mkdir(exist_ok=True, parents=True)
    results = pd.DataFrame(rows)
    results.to_csv(out / (c + "_bleeding_timing.csv"), index=False)
    pd.DataFrame(
        [
            dict(
                cohort=name,
                n=len(w),
                original_events=len(v),
                paired_events=hit.sum(),
                later_pairs=sum(hit & ~unchanged),
                new_terminal_heparin_checked=sum(check),
                excluded_terminal_uses=sum(check) - sum(selected.values()),
                competing_deaths=z.competing_death.sum(),
                live_discharge=z.live_discharge.sum(),
                admin=z.day28.sum(),
                days=len(z),
            )
        ]
    ).to_csv(out / (c + "_bleeding_check.csv"), index=False)
    print(
        results[["cohort", "pattern", "n", "observed", "hr", "ci_low", "ci_high"]].to_string(
            index=False
        )
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("cohort", choices=["mimic", "eicu"])
    parser.add_argument("database")
    for item in ("data", "predictions", "endpoint_scripts", "analysis_scripts", "out"):
        parser.add_argument(item, type=Path)
    a = parser.parse_args()
    sys.path.insert(0, str(a.analysis_scripts.resolve()))
    import revised_ccw as cc

    v = get_signals(a.cohort, a.database, a.data)
    run(a.cohort, a.database, a.data, a.predictions, a.endpoint_scripts, cc, a.out, v)
