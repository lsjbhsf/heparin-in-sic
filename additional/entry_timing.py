__version__ = "2.1.0"
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

model, endpoints, capture, icustays, admissions, patient, output = map(Path, sys.argv[1:])
sys.path.insert(0, str(model.resolve()))
import revised_ccw as cc

primary = cc.core.SCHEMES[1]


def read(path, fields):
    return pd.read_csv(path, usecols=fields.split(), encoding="utf-8-sig", low_memory=False)


def keyed(path, fields, key="stay_id"):
    df = read(path, fields).set_index(key)
    assert df.index.is_unique
    return df


def dt(x):
    return pd.to_datetime(x, format="mixed")


def hours(x):
    return x.dt.total_seconds() / 3600


def overview(k, t):
    result = dict(cohort=k, n=len(t))
    for name in ["hospital_to_icu", "icu_to_sic", "hospital_to_sic", "history", "icu_to_qualifying_sofa"]:
        if name in t:
            result.update({name + suffix: value for suffix, value in zip(
                ["_q1", "_median", "_q3"], t[name].quantile([.25, .50, .75]))})
    long = t.hospital_to_icu.ge(24)
    late = t.icu_to_sic.ge(24)
    full = t.hospital_to_sic.ge(24)
    result.update(
        before_icu=t.icu_to_sic.lt(0).sum(),
        before_hospital=t.hospital_to_sic.lt(0).sum(),
        hospital_24h_at_icu=long.sum(),
        full_history=full.sum(),
        full_with_24h_at_icu=(full & long).sum(),
        full_with_shorter_stay_then_24h_in_icu=(full & ~long & late).sum(),
        full_with_two_shorter_intervals=(full & ~long & ~late).sum(),
    )
    return result


def public_intervals(k, f):
    if k == "mimic":
        d = keyed(capture / "mimic_capture.csv", "stay_id t0 sic_hours available_hours sepsis_hours").loc[f.index]
        i = keyed(icustays, "stay_id hadm_id intime").loc[f.index]
        h = keyed(admissions, "hadm_id admittime", "hadm_id")
        t = dt(f.t0)
        assert t.eq(dt(d.t0)).all()
        start = dt(i.intime)
        admission = dt(i.hadm_id.map(h.admittime))
        f["hospital_to_icu"] = hours(start - admission)
        f["icu_to_sic"] = hours(t - start)
        f["hospital_to_sic"] = hours(t - admission)
        f["icu_to_qualifying_sofa"] = d.sepsis_hours
    else:
        d = keyed(capture / "eicu_capture_all.csv", "stay_id t0 sic_hours available_hours hospitaladmitoffset").loc[f.index]
        h = keyed(patient, "patientunitstayid hospitaladmitoffset", "patientunitstayid").loc[f.index]
        s = keyed(capture / "sepsis.csv", "stay_id sepsis_onset_offset").loc[f.index]
        original = keyed(capture / "original_sic.csv", "stay_id sic_onset_offset").loc[f.index]
        assert f.t0.eq(original.sic_onset_offset).all() and f.t0.eq(d.t0).all()
        assert d.hospitaladmitoffset.eq(h.hospitaladmitoffset).all()
        f["hospital_to_icu"] = -h.hospitaladmitoffset / 60
        f["icu_to_sic"] = f.t0 / 60
        f["hospital_to_sic"] = (f.t0 - h.hospitaladmitoffset) / 60
        f["icu_to_qualifying_sofa"] = s.sepsis_onset_offset / 60
    f["history"] = f.hospital_to_sic.clip(0, 24)
    np.testing.assert_allclose(f.icu_to_sic, d.sic_hours, atol=1e-7)
    np.testing.assert_allclose(f.history, d.available_hours, atol=1e-7)
    assert f.icu_to_qualifying_sofa.notna().all()


def risk_set(k):
    included = {"stay_id", "eligible_clean", "gender", "t0", *cc.core.BASELINE_HEMOSTATIC_COLUMNS, *primary.baseline}
    daily = {"stay_id", "day_index", "event", "live_discharge", "competing_death", "tstart", "tstop",
             "daily_heparin_use", *cc.core.HEMOSTATIC_COLUMNS, *primary.time_varying}
    w = pd.read_csv(endpoints / (k + "_wide.csv"), usecols=included.__contains__, low_memory=False)
    w = w[w.eligible_clean.eq(1)].copy()
    assert w.stay_id.is_unique
    w["gender_num"] = w.gender.astype("string").str.upper().map(
        {"M": 1., "MALE": 1., "1": 1., "F": 0., "FEMALE": 0., "0": 0.}).fillna(cc.core.numeric(w.gender))
    w["baseline_rescue_hemostasis"] = cc.core.make_binary_composite(w, cc.core.BASELINE_HEMOSTATIC_COLUMNS)
    a = pd.read_csv(endpoints / (k + "_mortality.csv"), usecols=daily.__contains__, low_memory=False)
    a["daily_rescue_hemostasis"] = cc.core.make_binary_composite(a, cc.core.HEMOSTATIC_COLUMNS)
    z = a.merge(w[["stay_id", *primary.baseline]], on="stay_id", validate="m:1")
    z["stay_key"] = cc.core.normalize_id(z.stay_id)
    z["predicted_class"] = np.nan
    w["stay_key"] = cc.core.normalize_id(w.stay_id)
    z = cc.exposure.recompute_initiation(z).reset_index(drop=True)
    w, z = cc.add_events(w, z, "mortality")
    return w.set_index("stay_id"), z


def refit(k, label, w, a, scheme=primary):
    sub = a[a.stay_id.isin(w.index)].copy()
    fit, baseline = cc.probabilities(sub, scheme)
    assert set(baseline) == set(scheme.baseline)
    clones = cc.core.trim_weights(cc.clone(fit, 5), .05, .95)[0]
    est = cc.core.fit_effect(clones)
    return dict(cohort=k, analysis=label, n=len(w), deaths=w.observed.sum(),
                icu_to_sic_h=w.icu_to_sic.median(), history_h=w.history.median(),
                hr=est["hr"], ci_low=est["ci_low"], ci_high=est["ci_high"])


clock_rows, fits = [], []
with threadpool_limits(1):
    for k in ["mimic", "eicu"]:
        w, z = risk_set(k)
        public_intervals(k, w)
        clock_rows.append(overview(k, w))
        fits.append(refit(k, "Primary", w, z))
        fits.append(refit(k, "SIC at or after hospital admission", w[w.hospital_to_sic.ge(0)], z))

output.mkdir(exist_ok=True, parents=True)
pd.DataFrame(clock_rows).to_csv(output / "entry_timing.csv", index=False)
pd.DataFrame(fits).to_csv(output / "entry_mortality.csv", index=False)
