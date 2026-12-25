__version__ = "2.1.0"
import sys
from pathlib import Path
import pandas as pd, numpy as np
from functools import lru_cache

analysis, results, ep, predictions, stats = map(Path, sys.argv[1:])
stats.mkdir(exist_ok=True, parents=True)
co = ["MIMIC-IV", "eICU"]
codes = ["mimic", "eicu"]
M = "mortality"
B = "bleeding"
H = "harmonized_primary"


@lru_cache(None)
def df(k):
    return pd.read_csv(results / (k + ".csv"), keep_default_na=True)


def subset(t, **kw):
    if isinstance(t, str):
        t = df(t)
    for k, v in kw.items():
        t = t[t[k].eq(v)]
    return t


def one(t, **kw):
    a = subset(t, **kw)
    assert len(a) == 1, (str(t)[:30], kw, len(a))
    return a.iloc[0]


def effect(c, o=M, k=0, g=5, t=0.05, s=H, r="all"):
    return one("effects", cohort=c, outcome=o, pattern=k, grace=g, trim=t, scheme=s, restriction=r)


def pooled(o=M, k=0):
    return one("pooled_primary", outcome=o, pattern=k)


def absolute(c, o=M, k=0):
    return one(
        "absolute",
        cohort=c,
        outcome=o,
        pattern=k,
        grace=5,
        trim=0.05,
        weighted=True,
        scheme=H,
        restriction="all",
    )


def inter(c, o=M, g=5, t=0.05):
    return one(
        "interaction", cohort=c, outcome=o, grace=g, trim=t, scheme=H, restriction="all"
    ).global_p


def extra(c, a, o=M, k=0, g=5, t=0.05):
    return one("additional", cohort=c, outcome=o, analysis=a, pattern=k, grace=g, trim=t)


def fmt(x, n=3):
    return "NE" if pd.isna(x) else f"{x:.{n}f}"


def num(x):
    return f"{int(x):,}"


def pv(x):
    return "NE" if pd.isna(x) else ("<0.001" if x < 0.001 else fmt(x))


def ci(x, l, h, n=3):
    return "NE" if pd.isna(x) else f"{fmt(x,n)} ({fmt(l,n)} to {fmt(h,n)})"


def hr(x):
    return ci(x.hr, x.ci_low, x.ci_high)


def hk(x):
    return ci(x.hr, x.mhk_lo, x.mhk_hi)


def span(l, h, n=3):
    return f"{fmt(l,n)} to {fmt(h,n)}"


def rd(x):
    return ci(x.rd * 100, x.lo * 100, x.hi * 100, 2)


def perc(a, b):
    return f"{num(a)} ({100*a/b:.1f}%)" if b else "NE"


def median(x):
    x = pd.to_numeric(x, errors="coerce").dropna()
    return f"{x.median():.1f} ({x.quantile(.25):.1f}, {x.quantile(.75):.1f})" if len(x) else "NE"


def across(f):
    return ", ".join(f(c) for c in co)


def key(x):
    return x.astype(str).str.strip().str.replace(r"\.0$", "", regex=True)


@lru_cache(None)
def wide(c, o=M):
    a = pd.read_csv(analysis / f"{codes[co.index(c)]}_{o}_analytic.csv", low_memory=False)
    a["key"] = key(a.stay_id)
    pred = pd.read_csv(predictions, low_memory=False)
    pred = subset(pred, cohort=c)
    pred["key"] = key(pred.stay_id)
    a["label"] = a.key.map(pred.set_index("key").observed_class)
    assert a.key.is_unique and a.predicted_class.notna().all()
    assert len(a) == effect(c, o).n and a.observed.sum() == effect(c, o).observed
    return a


@lru_cache(None)
def daily(c, o=M):
    a = pd.read_csv(ep / f"{codes[co.index(c)]}_{o}.csv", low_memory=False)
    a["key"] = key(a.stay_id)
    a = a[a.key.isin(wide(c, o).key)].copy()
    assert a.key.nunique() == len(wide(c, o))
    return a


def ess(c, arm, day=5, t=0.05, o=M):
    return one(
        "ess", cohort=c, outcome=o, arm=arm, day=day, trim=t, grace=5, scheme=H, restriction="all"
    )


def smd(c, day):
    return (
        subset(
            "balance", cohort=c, outcome=M, day=day, trim=0.05, grace=5, scheme=H, restriction="all"
        )
        .smd.abs()
        .max()
    )


def wgt(c, arm, stage="analysis", o=M, t=0.05):
    return one(
        "weights",
        cohort=c,
        outcome=o,
        arm=arm,
        stage=stage,
        trim=t,
        grace=5,
        scheme=H,
        restriction="all",
    )


def spec(c, k=2):
    return one("specifications", cohort=c, outcome=M, pattern=k)


def basevals(a):
    vals = [
        median(a.anchor_age),
        "",
        perc(a.gender_num.eq(0).sum(), a.gender_num.count()),
        perc(a.gender_num.eq(1).sum(), a.gender_num.count()),
    ] + [median(a[k]) for k in ["sofa_at_onset", "inr_max", "pt_max", "ptt_max", "plt_min"]]
    for k in ["vaso_use_baseline", "vent_use_baseline", "rrt_use_baseline", "observed"]:
        vals += ["", perc(a[k].eq(0).sum(), a[k].count()), perc(a[k].eq(1).sum(), a[k].count())]
    return vals


def baseline():
    groups = [wide(c) for c in co]
    groups.insert(0, pd.concat(groups, ignore_index=True))
    names = [
        "Age, years",
        "Sex",
        "Female",
        "Male",
        "mSOFA at T0, points",
        "INR, maximum",
        "PT, maximum, s",
        "APTT, maximum, s",
        "Platelets, minimum, ×10⁹/L",
        "Vasoactive agent",
        "No",
        "Yes",
        "Mechanical ventilation",
        "No",
        "Yes",
        "Renal replacement therapy",
        "No",
        "Yes",
        "28-day in-hospital death",
        "No",
        "Yes",
    ]
    return [
        ["Characteristic"] + [f"{n}\nN = {len(g):,}" for n, g in zip(["Overall"] + co, groups)]
    ] + list(zip(names, *map(basevals, groups)))


def fraction(a, b):
    return f"{num(a)}/{num(b)} ({100 * a / b:.1f}%)" if b else "NE"


def descriptors():
    timing = []
    interventions = [[], []]
    missing = []
    labelled = []
    follow = []
    allmiss = []
    for c in co:
        a = wide(c)
        b = daily(c)
        start = a.init_day
        for label, mask in [(f"Day {j}", start.eq(j)) for j in range(5)] + [
            ("Days 5–27", start.ge(5)),
            ("No record during follow-up", start.isna()),
        ]:
            timing.append([c, label, fraction(mask.sum(), len(a))])
        days = b.groupby("key").daily_heparin_use.sum()
        timing.append(
            [
                c,
                "Recorded days of use among early users, median (IQR)",
                median(days.reindex(a.loc[start.lt(5), "key"])),
            ]
        )
        cats = [
            (
                "Any hemostatic/blood-product intervention",
                "ffp plt cryo pcc vitk antifib protamine fibrinogen prbc rfviia".split(),
            ),
            ("Fresh frozen plasma", ["ffp"]),
            ("Platelets", ["plt"]),
            ("Packed red blood cells", ["prbc"]),
            ("Cryoprecipitate/fibrinogen", ["cryo", "fibrinogen"]),
            (
                "PCC, vitamin K or other rescue therapy",
                ["pcc", "vitk", "antifib", "protamine", "rfviia"],
            ),
        ]
        flags = {}
        for h in [5, 28]:
            y = b[b.day_index < h]
            for title, names in cats:
                cols = ["daily_hemo_" + x for x in names if "daily_hemo_" + x in y]
                flags[h, title] = y[cols].gt(0).any(axis=1).groupby(y.key).max() if cols else None
        for k in range(4):
            for early, txt in [(True, "Use within 120 h"), (False, "No use within 120 h")]:
                sub = a[start.lt(5).eq(early) & (a.predicted_class.eq(k) if k else True)]
                head = [c] + ([f"Pattern {k}"] if k else []) + [txt]
                rows = interventions[int(k > 0)]
                rows.append(
                    head
                    + [
                        "Baseline",
                        cats[0][0],
                        fraction(sub.baseline_rescue_hemostasis.gt(0).sum(), len(sub)),
                    ]
                )
                for h in [5] if k else [5, 28]:
                    for title, _ in cats:
                        f = flags[h, title]
                        rows.append(
                            head
                            + [
                                "First 120 h" if h == 5 else "Through day 28",
                                title,
                                (
                                    "Unavailable"
                                    if f is None
                                    else fraction(f.reindex(sub.key).sum(), len(sub))
                                ),
                            ]
                        )
        for title, col in zip(
            [
                "Minimum PLT",
                "Maximum INR",
                "Maximum PT",
                "Maximum APTT",
                "Minimum fibrinogen",
                "Minimum hemoglobin",
            ],
            ["plt_min", "inr_max", "pt_max", "ptt_max", "fibrinogen_min", "hgb_min"],
        ):
            for group, sub in [
                ("Overall", a),
                ("Use within 120 h", a[start.lt(5)]),
                ("No use within 120 h", a[~start.lt(5)]),
                ("Died in hospital by day 28", a[a.observed == 1]),
                ("No observed death by day 28", a[a.observed == 0]),
            ]:
                missing.append([c, title, group, fraction(sub[col].isna().sum(), len(sub))])
        for lab in [True, False]:
            u = a[a.label.notna() == lab]
            labelled.append([c, "Yes" if lab else "No", num(len(u))])
        for o in [M, B]:
            w = wide(c, o)
            l = daily(c, o)
            f = one("features", cohort=c, outcome=o, scheme=H, restriction="all")
            end = l.sort_values("day_index").groupby("key").tail(1)
            follow.append(
                [
                    c,
                    o,
                    num(len(w)),
                    median(end.tstop),
                    num(end.event.sum()),
                    num(end.live_discharge.sum()),
                    num(end.competing_death.sum()),
                    num(end.day28.sum()),
                ]
            )
            for level, panel, cols in [
                ("Baseline", w, f.baseline.split()),
                ("Daily", l, f.daily.split()),
            ]:
                for v in cols:
                    if v == "daily_rescue_hemostasis" and v not in panel:
                        panel[v] = panel.filter(regex="^daily_hemo_(?:ffp|plt|cryo|pcc|vitk|antifib|protamine|fibrinogen|prbc|rfviia)$").gt(0).any(axis=1).astype(int)
                    allmiss.append([c, o, level, v, len(panel), panel[v].isna().sum()])
    for name, cols, rows in [
        ("label_counts", "Cohort|Label|N", labelled),
        ("follow", "Cohort|Outcome|N|Days|Events|Discharged|Other deaths|Day 28", follow),
        ("missing_all", "Cohort|Outcome|Level|Variable|Denominator|Missing", allmiss),
    ]:
        pd.DataFrame(rows, columns=cols.split("|")).to_csv(stats / (name + ".csv"), index=False)
    return [timing, *interventions, missing]


pd.DataFrame(baseline()).to_csv(stats / "baseline.csv", header=False, index=False)
for name, rows in zip(
    ["timing", "interventions_5d", "interventions_28d", "missing"], descriptors()
):
    pd.DataFrame(rows).to_csv(stats / (name + ".csv"), index=False, header=False)
