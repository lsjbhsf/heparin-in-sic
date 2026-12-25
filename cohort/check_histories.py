__version__ = "2.1.0"
import sys
from pathlib import Path
import pandas as pd, numpy as np

P = Path("private")
root = Path(sys.argv[1])


def read(path):
    return pd.read_csv(path, low_memory=False)


def wide(path):
    return read(path).set_index("stay_id", verify_integrity=True)


def compare(x, y, scope, rows):
    if scope == "baseline":
        assert x.gender.fillna("").astype(str).equals(y.gender.fillna("").astype(str))
        assert np.allclose(x.bun_max, y.bun_max, equal_nan=True)
    for k in sorted(set(x) & set(y)):
        if k.startswith(("daily_", "baseline_hemo_")) or k in [
            "event",
            "competing_death",
            "live_discharge",
            "tstart",
            "tstop",
            "anchor_age",
            "sofa_at_onset",
            "hr_max",
            "map_min",
            "rr_max",
            "temp_max",
            "spo2_min",
            "inr_max",
            "ptt_max",
            "plt_min",
            "hgb_min",
            "wbc_max",
            "cr_max",
            "bili_total_max",
            "vaso_use_baseline",
            "vent_use_baseline",
            "rrt_use_baseline",
            "charlson_comorbidity_index",
            "days_to_death",
            "days_to_discharge",
            "days_to_bleeding",
            "outcome_mort_28d",
            "outcome_bleeding_event",
        ]:
            bad = ~np.isclose(x[k], y[k], equal_nan=True, rtol=1e-6, atol=1e-9)
            rows.append(dict(scope=scope, field=k, compared=len(x), different=bad.sum()))


for tag in sys.argv[2:]:
    n = tag.split("_")[0]
    rows = []
    w = wide(P / (tag + "_wide.csv")).query("eligible_clean==1")
    old = wide(root / (n + "_wide.csv")).query("eligible_clean==1")
    both = old.index.intersection(w.index)
    same = (
        (
            pd.to_datetime(w.loc[both, "t0"], format="mixed")
            == pd.to_datetime(old.loc[both, "t0"], format="mixed")
        )
        if n == "mimic"
        else w.loc[both, "t0"] == old.loc[both, "t0"]
    )
    ids = both[same]
    compare(w.loc[ids], old.loc[ids], "baseline", rows)
    for y in ["mortality", "bleeding"]:

        def daily(folder, prefix):
            a = read(folder / (prefix + "_" + y + ".csv"))
            return (
                a[a.stay_id.isin(ids)]
                .set_index(["stay_id", "day_index"], verify_integrity=True)
                .sort_index()
            )

        a = daily(P, tag)
        b = daily(root, n)
        print(
            tag,
            y,
            "same-origin stays",
            len(ids),
            "day mismatch",
            len(a.index.symmetric_difference(b.index)),
        )
        assert a.index.equals(b.index)
        common = a.index.intersection(b.index)
        a = a.loc[common]
        b = b.loc[common]
        if y == "bleeding":
            terminal = a.event.eq(1)
            for k in set(a) & set(b):
                if k.startswith("daily_") and k not in ["daily_heparin_use", "daily_ppi_use"]:
                    b.loc[terminal, k] = np.nan
        compare(a, b, y, rows)
    t = pd.DataFrame(rows)
    t.to_csv(tag + "_same_origin_checks.csv", index=False)
    print(t[t.different > 0].to_string(index=False))
