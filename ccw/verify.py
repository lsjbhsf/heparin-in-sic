__version__ = "2.1.2"
import sys
from pathlib import Path
import numpy as np
import pandas as pd


GRID = {"MIMIC-IV": 108, "eICU": 114}
OUTCOMES = ("mortality", "bleeding")


def check(folder):
    read = lambda name: pd.read_csv(folder / (name + ".csv"))
    p = read("primary")
    s = read("specifications")
    a = read("absolute")
    c = read("curves")
    e = read("ess")
    x = read("effects")
    for frame in (p, s, a, c, e, x):
        assert set(frame.cohort) == set(GRID)
        assert set(frame.outcome) == set(OUTCOMES)
    if (folder / "additional.csv").is_file():
        other = read("additional")
        r = "no_early_hemostasis"
        original = x[x.restriction.eq(r) & x.pattern.eq(0) & x.grace.eq(4)
                     & x.trim.eq(.01) & x.scheme.eq("harmonized_primary")]
        principal = other[other.analysis.eq(r) & other.pattern.eq(0)
                          & other.grace.eq(5) & other.trim.eq(.05)]
        restricted = pd.concat([original, principal], ignore_index=True)
        keys = ["cohort", "outcome"]
        assert len(restricted) == 2 * len(GRID) * len(OUTCOMES)
        assert not restricted.duplicated(keys + ["grace"]).any()
        assert restricted.groupby(keys)[["n", "observed"]].nunique().eq(1).all().all()
        cols = keys + ["grace", "trim", "n", "early", "observed", "hr", "ci_low", "ci_high", "p"]
        restricted[cols].rename(columns={"observed": "admissions_with_outcome"}).to_csv(
            folder / "restricted_admissions.csv", index=False
        )
    spec_count = 3 * sum(GRID.values())
    assert len(p) == 4 * len(OUTCOMES) * len(GRID)
    assert len(x) == 4 * len(OUTCOMES) * sum(GRID.values())
    assert s.groupby("outcome").total.sum().eq(spec_count).all()
    for name, total in GRID.items():
        specs = s[s.cohort.eq(name)]
        assert specs.total.eq(total).all()
        assert len(specs) == len(OUTCOMES) * 3
        assert not specs.duplicated(["outcome", "pattern"]).any()
    assert (
        p.groupby(["cohort", "outcome"])
        .apply(
            lambda q: q.loc[q.pattern == 0, "observed"].iloc[0]
            == q.loc[q.pattern != 0, "observed"].sum(),
            include_groups=False,
        )
        .all()
    )
    assert (p.unique_retained <= p.observed).all() and (p.events >= p.unique_retained).all()
    fit = x[x.hr.notna()]
    assert fit.unique_retained.ge(10).all()
    assert fit.events.lt(2 * fit.unique_retained).all()
    assert x.loc[x.hr.isna(), ["ci_low", "ci_high", "p", "fdr"]].isna().all().all()
    assert (e.ess <= e.n + 1e-7).all()
    assert np.allclose(a.rd, a.risk1 - a.risk0)
    assert ((a.lo <= a.rd) & (a.rd <= a.hi)).all()
    k = ["cohort", "outcome", "grace", "trim", "pattern", "weighted", "arm"]
    g = c.groupby(k)
    assert g.size().eq(28).all()
    assert g.risk.diff().fillna(0).ge(-1e-10).all()
    assert g.km.diff().fillna(0).le(1e-10).all()
    assert c.risk.between(-1e-10, 1 + 1e-10).all()
    for arm in (0, 1):
        q = a.merge(
            c[c.day.eq(27) & c.arm.eq(arm)], on=k[:-1], validate="1:1", suffixes=("", "_curve")
        )
        assert len(q) == len(a)
        np.testing.assert_allclose(q["risk" + str(arm)], q.risk)
        np.testing.assert_allclose(q["se" + str(arm)], q.se_curve)
        np.testing.assert_allclose(q["events" + str(arm)], q.events_before + q.events)
    for _, q in p.groupby(["cohort", "outcome"]):
        v = q[q.pattern.eq(0)].iloc[0]
        assert v.n == v.n_stays
        assert v.n == q[q.pattern.gt(0)].n.sum()
    print(
        f"Validated cohort totals, unique events, {spec_count} specifications per outcome, "
        "fixed-day ESS, paired absolute differences and all curve points."
    )


if __name__ == "__main__":
    check(Path(sys.argv[1]))
