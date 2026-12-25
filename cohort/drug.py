__version__ = "2.1.0"
import sys
import pandas as pd
from pathlib import Path
from threadpoolctl import threadpool_limits

sys.path.insert(0, sys.argv[1])
import revised_ccw as cc

root = Path(sys.argv[2])
P = Path("private")


def counts(n, raw, cols):
    row = {"cohort": n, "with_record": raw.stay_id.nunique()}
    for col in cols:
        row[col] = raw.loc[raw[col], "stay_id"].nunique()
    for label, g in raw.groupby("src"):
        row[label] = g.stay_id.nunique()
    return row


def run(n):
    name = {"mimic": "MIMIC-IV", "eicu": "eICU"}[n]
    x = pd.read_csv(P / (n + "_exposure.csv"), low_memory=False)
    rt = x.route.fillna("").astype(str).str.strip().str.lower()
    x["sc"] = rt.str.match("^(s[. ]?[cq]|subc|subq)")
    x["iv"] = rt.str.match("^(iv|intraven)")
    x["line"] = rt.str.contains("cathet|dialy|lock|flush|circuit|intracannula")
    x["route_known"] = ~rt.isin(["", "unknown", "other", "unspecified", "nan"])
    x["dose_numeric"] = x.dose.astype(str).str.contains("[1-9]")
    x["dose_and_unit"] = x.dose_numeric & (
        x.unit.fillna("").astype(str).str.strip().ne("")
        | x.dose.astype(str).str.contains("(?i)mg|units?|iu")
    )
    cols = ["sc", "iv", "line", "route_known", "dose_numeric", "dose_and_unit"]
    y = "mortality"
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
        name, dict(wide=root / (n + "_wide.csv"), long=root / (n + "_" + y + ".csv")), pred
    )
    w = w[w["eligible_clean"] == 1].copy()
    l = l[l.stay_id.isin(w.stay_id)].copy()
    w, l = cc.add_events(w, l, y)
    v = x[x.day < x.stay_id.map(l.groupby("stay_id").tstop.max())].copy()
    early = v[v.day < 5]
    dose = (
        (early.dose.fillna("").astype(str) + early.unit.fillna("").astype(str))
        .str.lower()
        .str.replace(r"[,\s()]", "", regex=True)
    )
    source = early.src.eq("eMAR") if n == "mimic" else early.src.eq("medication") & early.sc
    summary = {
        k: early.loc[source & dose.str.fullmatch(pattern), "stay_id"].nunique()
        for k, pattern in [
            ("5000_units", r"5000(?:[.]0+)?units?"),
            ("40_mg", r"40(?:[.]0+)?mg"),
            ("30_mg", r"30(?:[.]0+)?mg"),
        ]
    }
    pd.DataFrame(
        [dict(eligible_source=early.loc[source, "stay_id"].nunique(), **summary)]
    ).to_csv(n + "_dose_examples.csv", index=False)
    pd.DataFrame(
        [
            dict(period=tag, **counts(n, d, cols))
            for tag, d in [("120h", early), ("followup", v)]
        ]
    ).to_csv(n + "_drug_detail.csv", index=False)


with threadpool_limits(1):
    for n in sys.argv[3:]:
        run(n)
