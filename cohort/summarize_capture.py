__version__ = "2.1.0"
import pandas as pd, numpy as np, sys
from pathlib import Path

root = Path(sys.argv[1])
cap=Path(sys.argv[2]) if len(sys.argv)>2 else Path("private")
rows = []
for n in ["mimic", "eicu"]:
    x = pd.read_csv(
        cap / (n + ("_capture_all.csv" if n == "eicu" else "_capture.csv"))
    ).set_index("stay_id", verify_integrity=True)
    w = pd.read_csv(root / (n + "_wide.csv"), low_memory=False).set_index(
        "stay_id", verify_integrity=True
    )
    assert set(w.index) == set(x.index)
    x = x.loc[w.eligible_clean.eq(1)]
    row = dict(
        cohort=n,
        n=len(x),
        sic_before_icu=sum(x.sic_hours < 0),
        sic_before_sepsis=sum(x.sic_hours < x.sepsis_hours),
        sic_before_infection=sum(x.sic_hours < x.infection_hours),
        full_baseline=sum(x.available_hours == 24),
    )
    for a in ["sepsis_hours", "sic_hours", "infection_hours", "available_hours"]:
        row.update(
            {
                a + k: v
                for k, v in zip(
                    ["_min", "_q1", "_median", "_q3", "_max"],
                    x[a].quantile([0, 0.25, 0.5, 0.75, 1]),
                )
            }
        )
    if n == "mimic":
        row.update(later_icu=sum(x.seq > 1), years=str(sorted(x.anchor_year_group.unique())))
    else:
        a = pd.read_csv(cap/"sepsis.csv").set_index("stay_id")
        r = pd.read_csv(cap/"ref.csv")
        x["sepsis_hours"] = a.sepsis_onset_offset / 60
        x["infection_hours"] = a.infection_onset_offset / 60
        x["baseline_score"] = a.baseline_score
        x["latest_sofa"] = r.groupby("stay_id").event_offset.max()
        x["original_ref"] = r.groupby("stay_id").sofa_24hours.min()
        x["past_ref"] = (
            r[r.event_offset <= r.stay_id.map(x.t0)].groupby("stay_id").sofa_24hours.min()
        )
        row.update(
            sic_before_sepsis=sum(x.sic_hours < x.sepsis_hours),
            sic_before_infection=sum(x.sic_hours < x.infection_hours),
        )
        for col in ["sepsis_hours", "infection_hours"]:
            row.update(
                {
                    col + k: v
                    for k, v in zip(
                        ["_min", "_q1", "_median", "_q3", "_max"],
                        x[col].quantile([0, 0.25, 0.5, 0.75, 1]),
                    )
                }
            )
        x["strict_past_reference_lowered_later"] = x.original_ref < x.past_ref
        x["later_sofa"] = x.latest_sofa > x.t0
        x["diagnosis_after"] = x.diag_time > x.t0
        x["no_earlier_sofa"] = x.past_ref.isna() & x.original_ref.notna()
        assert x.original_ref.fillna(0).eq(x.baseline_score).all()
        assert x.text_vent.eq("t").astype(int).eq(x.vent_use_baseline).all()
        assert x.text_vaso.fillna(0).eq(x.vaso_use_baseline).all()
        row.update(
            later_icu=sum(x.unitvisitnumber > 1),
            years=str(sorted(x.hospitaldischargeyear.unique())),
            hospitals=x.hospitalid.nunique(),
            early_t0=sum(x.t0 < 1440),
            missing_diagnosis=x.diag_time.isna().sum(),
        )
        fields = [
            "strict_past_reference_lowered_later",
            "later_sofa",
            "diagnosis_after",
            "no_earlier_sofa",
        ]
        for a in ["vent_rows", "vaso_rows", "rc_rows", "inf_rows"]:
            x[a] = x[a].notna()
            fields.append(a)
        for a in ["rc_vent", "rc_cross", "inf_vaso"]:
            x[a] = x[a].eq("t")
        for a, b in [("vent_use_baseline", "rc_vent"), ("vaso_use_baseline", "inf_vaso")]:
            x[a + "_both"] = x[a].eq(1) & x[b]
            x[a + "_other_only"] = x[a].eq(0) & x[b]
            fields.extend([a, b, a + "_both", a + "_other_only"])
        fields.append("rc_cross")
        g = x.groupby("hospitalid")[fields].sum()
        g.insert(0, "n", x.groupby("hospitalid").size())
        g.to_csv(cap/"site_counts.csv")
        pd.DataFrame(
            dict(
                total=g.sum(),
                sites_positive=(g > 0).sum(),
                site_median_pct=g.div(g.n, axis=0).median() * 100,
                site_q1_pct=g.div(g.n, axis=0).quantile(0.25) * 100,
                site_q3_pct=g.div(g.n, axis=0).quantile(0.75) * 100,
            )
        ).to_csv("eicu_support.csv")
    rows.append(row)
pd.DataFrame(rows).to_csv("timing.csv", index=False)
