__version__ = "2.1.0"
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from endpoint_followup import original, read, key


def summarize(root, out, c):
    raw, old = original(root, c)
    w = key(out / (c + "_wide.csv"))
    rows = []
    for y in ["mortality", "bleeding"]:
        d = read(out / (c + "_" + y + ".csv"))
        assert not d.duplicated(["stay_id", "day_index"]).any()
        assert (d.tstop > d.tstart).all()
        assert d.tstop.le(28).all()
        assert d.day_index.eq(d.groupby("stay_id").cumcount()).all()
        assert d.tstart.eq(d.day_index).all()
        nonlast = d.stay_id.duplicated(keep="last")
        assert d.tstop[nonlast].eq(d.tstart[nonlast] + 1).all()
        status = d[["event", "competing_death", "live_discharge", "day28", "unknown_disposition"]]
        assert status.sum(axis=1).eq(~nonlast).all()
        u = w[w["eligible_clean" if y == "mortality" else "eligible_bleeding_clean"].eq(1)]
        final = d[~nonlast].set_index("stay_id").loc[u.index]
        death = u.days_to_death.where(u.outcome_mort_28d.eq(1), np.inf)
        bleed = u.days_to_bleeding.where(u.outcome_bleeding_event.eq(1), np.inf)
        end = np.minimum(death, u.days_to_discharge).clip(upper=28)
        if y == "bleeding":
            end = np.minimum(end, bleed)
        assert np.allclose(final.tstop, end, rtol=0, atol=1e-8)
        assert final.event.eq((death if y == "mortality" else bleed).eq(end)).all()
        assert final.unknown_disposition.eq(0).all()
        assert final.live_discharge.eq(
            u.days_to_discharge.le(28) & death.gt(end) & final.event.eq(0)
        ).all()
        assert final.competing_death.eq(death.eq(end) & final.event.eq(0)).all()
        assert final.day28.eq(
            end.eq(28)
            & u.days_to_discharge.gt(28)
            & death.gt(28)
            & ((bleed.gt(28)) if y == "bleeding" else True)
        ).all()
        t = d[d.stay_id.isin(u.index)].copy()
        first = t[t.daily_heparin_use.eq(1)].groupby("stay_id").day_index.min().reindex(u.index)
        start = t.stay_id.map(first)
        control = start.isna() | t.day_index.lt(start)
        treatment = t.day_index.lt(5) | start.lt(5)
        death_days = np.ceil(end.round(10)) - 1
        oldlast = old.groupby("stay_id").day_index.max().reindex(u.index)
        rb = raw.loc[u.index]
        valid_bleed = rb.days_to_bleeding.where(rb.outcome_bleeding_event.eq(1), np.inf)
        post = death.eq(end) & valid_bleed.lt(death) & (y == "mortality")
        row = dict(
            cohort=c,
            endpoint=y,
            eligible=len(u),
            patients_with_prior_bleeding_and_subsequent_death=int(post.sum()),
            deaths_after_bleeding_on_later_day=int(
                (post & ((np.ceil(valid_bleed.round(10)) - 1) < death_days)).sum()
            ),
            same_interval_death_after_bleed=int(
                (post & ((np.ceil(valid_bleed.round(10)) - 1) == death_days)).sum()
            ),
            uncorrected_final_day_earlier_than_event=int(
                (final.event.eq(1) & oldlast.lt(death_days)).sum()
            ),
            person_intervals=len(t),
            unique_events=int(final.event.sum()),
            competing_deaths=int(final.competing_death.sum()),
            live_discharges=int(final.live_discharge.sum()),
            day28=int(final.day28.sum()),
            early=int(first.lt(5).sum()),
            control_clone_intervals=int(control.sum()),
            initiation_clone_intervals=int(treatment.sum()),
            retained_control_events=int(t.event[control].sum()),
            retained_initiation_events=int(t.event[treatment].sum()),
            retained_unique_events=int(t.event[control | treatment].sum()),
            events_contributed_to_both_compatible_clones=int(t.event[control & treatment].sum()),
        )
        assert (
            row["retained_unique_events"] + row["events_contributed_to_both_compatible_clones"]
            == row["retained_control_events"] + row["retained_initiation_events"]
        )
        rows.append(row)
    pd.DataFrame(rows).to_csv(out.parent / (c + "_risk_check.csv"), index=False)
    return rows


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("root", type=Path)
    p.add_argument("out", type=Path)
    p.add_argument("--cohorts", nargs="+", choices=["mimic", "eicu"], default=["mimic", "eicu"])
    a = p.parse_args()
    for c in a.cohorts:
        print(summarize(a.root, a.out, c))
