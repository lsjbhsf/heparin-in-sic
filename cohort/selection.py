__version__ = "2.1.0"
from pathlib import Path
import pandas as pd, sys, numpy as np

P = Path("private")
root = Path(sys.argv[1])


def read(p):
    return pd.read_csv(p, low_memory=False).set_index("stay_id", verify_integrity=True)


for n in sys.argv[2:]:
    m = n == "mimic"
    w = read(root / (n + "_wide.csv"))
    a = read(P / (n + "_select.csv"))
    steps = {"one_stay": len(a)}
    for k in [
        "prior_heparin",
        "drug_hx_rx_pre_t0",
        "dic_icd",
        "chronic_bleed_icd",
        "cirrhosis",
        "esrd_icd",
    ]:
        a = a[a["excl_" + k] == 0]
        steps[k] = len(a)
    assert set(w.index) <= set(a.index)
    extra = set(a.index) - set(w.index)
    if extra:
        assert not m
        t = pd.read_csv(P / "ties.csv")
        assert extra <= set(t[t.duplicated("uniquepid", keep=False)].stay_id)
    steps["unmatched_tied_stays"] = len(extra)
    steps["frozen"] = len(w)
    w = w[w.eligible_replay == 1]
    steps["nonnegative_or_missing_start"] = len(w)
    steps["positive_followup"] = sum(w.nonpositive_followup == 0)
    w = w[w.eligible_clean == 1]
    steps["known_status"] = len(w)
    pd.DataFrame([steps]).to_csv(n + "_selection_counts.csv", index=False)
    if m:
        s = read(P / "mimic_strict_onset.csv")
        assert len(s) == 21316
        dt = lambda q: pd.to_datetime(q, format="mixed")
        assert dt(w.t0).eq(dt(s.sic_onset_time.reindex(w.index))).all()
        d = (dt(s.strict_time.reindex(w.index)) - dt(w.t0)).dt.total_seconds() / 3600
    else:
        s = read(P / "strict_eicu_onsets.csv")
        d = (s.event_offset.reindex(w.index) - w.t0) / 60
    assert not (d < 0).any()
    pd.DataFrame(
        [
            dict(
                at_t0=(d == 0).sum(),
                ever=d.notna().sum(),
                later=(d > 0).sum(),
                delay_q1=d[d > 0].quantile(0.25),
                delay_median=d[d > 0].median(),
                delay_q3=d[d > 0].quantile(0.75),
            )
        ]
    ).to_csv(n + "_strict_timing.csv", index=False)
