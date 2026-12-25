__version__ = "2.1.1"
import numpy as np
import pandas as pd
import ccw_core as core
import _exposure_helpers as exposure
from additional_sensitivity import normalize_subtype, ppi_dataset


def supplement(w, l, b, record, probabilities, clone):
    def fit(label, ww, ll, g=5, t=0.05, patterns=(0, 2)):
        data, _ = probabilities(ll, core.SCHEMES[1])
        z = core.trim_weights(clone(data, g), t, 1 - t)[0]
        for p in patterns:
            a = z if p == 0 else z[z.predicted_class.eq(p)]
            h = ww if p == 0 else ww[ww.predicted_class.eq(p)]
            record(
                "additional",
                b,
                analysis=label,
                pattern=p,
                grace=g,
                trim=t,
                original_n=len(w),
                n=len(h),
                early=h.init_day.lt(g).sum(),
                observed=h.observed.sum(),
                **core.fit_effect(a)
            )

    def restrict(label, mask):
        ww = w[mask].copy()
        fit(label, ww, l[l.stay_key.isin(ww.stay_key)].copy())

    if "strict_at_t0" in w:
        restrict("coagulation_subtotal_at_t0", w.strict_at_t0.eq(1))
    ww, ll = exposure.apply_restriction(w, l, "no_baseline_hemostasis")
    fit("no_baseline_hemostasis", ww, ll)
    ww, ll = exposure.apply_restriction(w, l, "no_early_hemostasis")
    fit("no_early_hemostasis", ww, ll)
    if b["outcome"] != "mortality":
        return
    ww, ll, excluded = ppi_dataset(w, l)
    fit("ppi", ww, ll)
    subtype = w.hep_type_sensitive_mortality.map(normalize_subtype)
    for (early, t), g in w.groupby([w.init_day.lt(5), subtype]):
        record("subtypes", b, early=early, label=t, n=len(g), ever=g.init_day.notna().sum())
    restrict("exclude_lmwh_only", ~subtype.eq("LMWH"))
    restrict("nonusers_or_ufh_only", w.init_day.isna() | subtype.eq("UFH"))
    subset = w[w.init_day.isna() | subtype.eq("LMWH")]
    for pattern in (0, 2):
        group = subset if pattern == 0 else subset[subset.predicted_class.eq(pattern)]
        early = group.init_day.lt(5)
        record("additional", b, analysis="nonusers_or_lmwh_only", pattern=pattern,
               grace=5, original_n=len(w), n=len(group), early=int(early.sum()),
               observed=int(group.observed.sum()),
               early_observed=int(group.loc[early, "observed"].sum()),
               reporting="Descriptive counts only")
    for mode in ("exact_new_user", "exact_valid_new_user"):
        ww, ll, _ = exposure.prepare_exposure(w, l, mode)
        start = ll.stay_key.map(ww.set_index("stay_key").time_to_heparin_start_days)
        ll["daily_heparin_use"] = (start.ge(ll.day_index) & start.lt(ll.tstop)).astype(int)
        ll = exposure.recompute_initiation(ll)
        ww["init_day"] = ww.stay_key.map(ll.groupby("stay_key").init_day.first())
        fit(mode, ww, ll)
