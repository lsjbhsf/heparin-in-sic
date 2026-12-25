__version__ = "2.1.0"
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import chi2, t, norm
from statsmodels.stats.multitest import multipletests

sys.path.insert(0, str(Path(__file__).resolve().parent / "source"))
from additional_sensitivity import evalue_row

COHORTS = ("MIMIC-IV", "eICU")
PARTS = {
    "absolute", "additional", "balance", "contrasts", "curves", "effects", "ess",
    "features", "interaction", "last_weight", "observed", "probabilities", "subtypes",
    "time_test", "weights",
}


def meta(d):
    if "cohort" in d:
        d = d.loc[d.cohort.isin(COHORTS)]
        if d.cohort.duplicated().any():
            raise ValueError("Duplicate cohort estimates in a pooled comparison")
    a = d.dropna(subset=["hr", "ci_low", "ci_high"])
    k = len(a)
    df = k - 1
    if k < 2:
        return {"k": k}
    y = np.log(a.hr.to_numpy())
    v = (np.log(a.ci_high.to_numpy() / a.ci_low.to_numpy()) / 3.92) ** 2
    u = 1 / v
    Q = np.sum(u * (y - np.average(y, weights=u)) ** 2)
    tau = max(0.0, (Q - df) / (u.sum() - np.sum(u * u) / u.sum()))
    w = 1 / (v + tau)
    b = np.average(y, weights=w)
    v0 = 1 / w.sum()
    scale = np.sum(w * (y - b) ** 2) / df
    se = np.sqrt(v0 * max(1.0, scale))
    cv = t.ppf(0.975, df)

    def interval(m):
        return np.exp([b - m, b + m])

    dl = interval(1.96 * np.sqrt(v0))
    hk = interval(cv * se)
    mh = hk
    pi_hk = interval(cv * np.sqrt(tau + se**2)) if k >= 3 else [np.nan] * 2
    pi = interval(cv * np.sqrt(tau + v0)) if k >= 3 else [np.nan] * 2
    pi2 = interval(t.ppf(0.975, k - 2) * np.sqrt(tau + se**2)) if k >= 3 else [np.nan] * 2
    return dict(
        k=k,
        hr=np.exp(b),
        lo=dl[0],
        hi=dl[1],
        p=2 * norm.sf(abs(b) / np.sqrt(v0)),
        tau2=tau,
        Q=Q,
        Q_p=chi2.sf(Q, df),
        I2=max(0, 100 * (1 - df / Q)) if Q else 0,
        raw_scale=scale,
        hk_scale=max(1.0,scale),
        mhk_p=2 * t.sf(abs(b) / se, df) if se else np.nan,
        mhk_lo=mh[0],
        mhk_hi=mh[1],
        pi_lo=pi[0],
        pi_hi=pi[1],
        pi_hk_lo=pi_hk[0],
        pi_hk_hi=pi_hk[1],
        pi_kminus2_lo=pi2[0],
        pi_kminus2_hi=pi2[1],
    )


def summarize(d):
    v = d.hr.dropna()
    return dict(
        total=len(d),
        estimable=len(v),
        median=v.median(),
        q1=v.quantile(0.25),
        q3=v.quantile(0.75),
        minimum=v.min(),
        maximum=v.max(),
        below_one=v.lt(1).sum(),
        nominal=d.ci_high.lt(1).sum(),
        fdr=(d.ci_high.lt(1) & d.fdr.lt(0.05)).sum(),
    )


def by(frame, keys, fn):
    return pd.DataFrame(
        [
            {**dict(zip(keys, val)), **fn(d)}
            for val, d in frame.groupby(keys, sort=False, dropna=False)
        ]
    )


def main(out, parts):
    out.mkdir(parents=True, exist_ok=True)
    names = sorted({p.name for q in parts for p in q.glob("*.csv") if p.stem in PARTS})
    for name in names:
        v = pd.concat(
            [pd.read_csv(q / name) for q in parts if (q / name).is_file()], ignore_index=True
        )
        v = v.loc[v.cohort.isin(COHORTS)].reset_index(drop=True)
        if v.empty:
            continue
        if name == "curves.csv":
            keys = ["cohort", "outcome", "grace", "trim", "pattern", "weighted", "arm"]
            v = v.sort_values(keys + ["day"])
            g = v.groupby(keys)
            for col in ["events", "competing"]:
                v[col + "_before"] = g[col].cumsum() - v[col]
            for est, se in [("km", "km_se"), ("risk", "se")]:
                v[est + "_low"] = (v[est] - 1.96 * v[se]).clip(0, 1)
                v[est + "_high"] = (v[est] + 1.96 * v[se]).clip(0, 1)
        if name == "effects.csv":
            assert not v.duplicated(
                [
                    "cohort",
                    "outcome",
                    "family",
                    "restriction",
                    "scheme",
                    "grace",
                    "trim",
                    "pattern",
                ]
            ).any()
            v["fdr"] = np.nan
            for _, ix in (
                v.dropna(subset=["p"]).groupby(["outcome", "family", "pattern"]).groups.items()
            ):
                v.loc[ix, "fdr"] = multipletests(v.loc[ix, "p"], method="fdr_bh")[1]
            by(v[v.pattern > 0], ["outcome", "cohort", "pattern"], summarize).to_csv(
                out / "specifications.csv", index=False
            )
            core = v[v.family.eq("core")]
            pooled = by(core, ["outcome", "scheme", "grace", "trim", "pattern"], meta)
            pooled.to_csv(out / "pooled.csv", index=False)

            def primary(x):
                return x[x.grace.eq(5) & x.trim.eq(0.05) & x.scheme.eq("harmonized_primary")].copy()

            primary(pooled).to_csv(out / "pooled_primary.csv", index=False)
            pr = primary(core)
            pr[["e_point", "e_limit", "e_method"]] = pr.apply(
                lambda x: (
                    evalue_row(x.hr, x.ci_low, x.ci_high, 100 * x.observed / x.n)
                    if x.outcome == "mortality" and x.pattern in [0, 2]
                    else (np.nan, np.nan, None)
                ),
                axis=1,
                result_type="expand",
            )
            pr.to_csv(out / "primary.csv", index=False)
        v.to_csv(out / name, index=False)


if __name__ == "__main__":
    main(Path(sys.argv[1]), list(map(Path, sys.argv[2:])))
