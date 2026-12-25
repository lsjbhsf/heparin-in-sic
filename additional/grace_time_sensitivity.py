from pathlib import Path
import argparse
import sys

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

__version__ = "2.1.1"
COHORTS = ("MIMIC-IV", "eICU")


def panels(cc, data, predictions, cohort, outcome):
    key = cc.prefix[cohort]
    files = {"wide": data / f"{key}_wide.csv", "long": data / f"{key}_{outcome}.csv"}
    wide, daily = cc.core.load_cohort(cohort, files, predictions)
    flag = "eligible_clean" if outcome == "mortality" else "eligible_bleeding_clean"
    wide = wide.loc[wide[flag].eq(1)].copy()
    daily = daily.loc[daily.stay_key.isin(wide.stay_key)].copy()
    if wide.stay_key.duplicated().any() or daily.duplicated(["stay_key", "day_index"]).any():
        raise ValueError("Duplicate admissions or daily records")
    if not ((daily.tstop > daily.tstart) & (daily.tstop <= 28)).all():
        raise ValueError("Invalid follow-up intervals")
    wide, daily, _ = cc.exposure.prepare_exposure(wide, daily, "daily_as_recorded")
    return cc.add_events(wide, daily, outcome)


def event_counts(wide, clones, grace):
    early = wide.init_day.lt(grace)
    late = wide.init_day.ge(grace)
    none = wide.init_day.isna()
    out = {"n": len(wide), "observed": int(wide.observed.sum())}
    for name, mask in [("early", early), ("late", late), ("nonusers", none)]:
        out[name] = int(mask.sum())
        out[name + "_observed"] = int(wide.loc[mask, "observed"].sum())
    sets = []
    for strategy, name in [(0, "nonuse"), (1, "early_use")]:
        arm = clones.loc[clones.strategy.eq(strategy)]
        events = arm.loc[arm.event.eq(1)]
        if events.stay_key.duplicated().any():
            raise ValueError("Duplicate endpoint in a strategy")
        sets.append(set(events.stay_key))
        out[name + "_n"] = arm.stay_key.nunique()
        out[name + "_events"] = len(events)
        out[name + "_at_grace_end"] = int(arm.day_index.eq(grace).sum())
        out[name + "_events_after_grace"] = int(events.day_index.ge(grace).sum())
    control, use = sets
    outcome_ids = set(wide.loc[wide.observed.eq(1), "stay_key"])
    if not (control | use) <= outcome_ids:
        raise ValueError("Clone event absent from pre-cloning outcomes")
    out.update(
        shared_events=len(control & use),
        nonuse_only_events=len(control - use),
        early_use_only_events=len(use - control),
        unique_retained=len(control | use),
        events_not_retained=len(outcome_ids - (control | use)),
        events=len(control) + len(use),
        person_days=len(clones),
    )
    return out


def contrast(cc, wide, daily, grace, trim):
    paths, _ = cc.probabilities(daily, cc.core.SCHEMES[1])
    clones, _ = cc.core.trim_weights(cc.clone(paths, grace), trim, 1 - trim)
    out = event_counts(wide, clones, grace)
    if not cc.estimable(clones):
        raise ValueError("Insufficient clone events for the time comparison")
    design = cc.design(clones)
    for name, x in [
        ("cubic", design),
        ("step", design.assign(after_grace=clones.day_index.ge(grace).astype(float))),
    ]:
        if np.linalg.matrix_rank(x.to_numpy()) < x.shape[1]:
            raise ValueError("Rank-deficient time model")
        beta, cov = cc.core.fit_weighted_cloglog(x, clones.event, clones.weight, clones.stay_key)
        j = x.columns.get_loc("arm")
        se = np.sqrt(cov[j, j])
        if not np.isfinite(beta[j]) or not np.isfinite(se) or se <= 0:
            raise ArithmeticError("Invalid estimate or clustered standard error")
        out[name + "_se_log_hr"] = se
        for k, offset in [("hr", 0), ("ci_low", -1.96), ("ci_high", 1.96)]:
            out[name + "_" + k] = np.exp(beta[j] + offset * se)
    return out


def main():
    parser = argparse.ArgumentParser(
        description="Compare cubic baseline time with the same model plus a grace-period boundary indicator."
    )
    parser.add_argument("data", type=Path)
    parser.add_argument("ccw", type=Path)
    parser.add_argument("predictions", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--cohorts", nargs="+", choices=COHORTS, default=COHORTS)
    parser.add_argument("--grace-days", type=int, default=5)
    parser.add_argument("--trim", type=float, default=0.05)
    args = parser.parse_args()
    if not 0 < args.grace_days < 28 or not 0 <= args.trim < 0.5:
        parser.error("Invalid grace period or weight limits")
    sys.path.insert(0, str(args.ccw.resolve()))
    import revised_ccw as cc
    from additional_sensitivity import normalize_subtype

    pred = cc.core.read_csv(args.predictions)
    rows = []
    with threadpool_limits(1):
        for cohort in args.cohorts:
            for outcome in ("mortality", "bleeding"):
                w, d = panels(cc, args.data, pred, cohort, outcome)
                groups = {"all": w}
                if outcome == "mortality":
                    label = w.hep_type_sensitive_mortality.map(normalize_subtype)
                    groups["nonusers_or_lmwh_only"] = w.loc[w.init_day.isna() | label.eq("LMWH")]
                for population, subset in groups.items():
                    days = d.loc[d.stay_key.isin(subset.stay_key)].copy()
                    rows.append(dict(
                        cohort=cohort, outcome=outcome, analysis=population,
                        grace=args.grace_days, trim=args.trim,
                        **contrast(cc, subset, days, args.grace_days, args.trim),
                    ))
    args.output.mkdir(exist_ok=True, parents=True)
    pd.DataFrame(rows).to_csv(args.output / "grace_time_sensitivity.csv", index=False)


if __name__ == "__main__":
    main()
