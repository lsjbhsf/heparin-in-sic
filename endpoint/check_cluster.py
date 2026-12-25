__version__ = "2.1.0"
from pathlib import Path
import sys
import pandas as pd
import numpy as np
import statsmodels.api as sm
from scipy.stats import norm
from sklearn.linear_model import LogisticRegression
from sklearn.impute import SimpleImputer
from sklearn.preprocessing import StandardScaler
from threadpoolctl import threadpool_limits
from endpoint_followup import read

o = Path(sys.argv[1])
pred = read(sys.argv[2])
base = "anchor_age gender_num sofa_at_onset hr_max map_min plt_min inr_max ptt_max hgb_min cr_max bun_max vaso_use_baseline vent_use_baseline rrt_use_baseline baseline_rescue_hemostasis".split()
tv = "daily_plt_min daily_inr_max daily_ptt_max daily_cr_max daily_bili_max daily_vaso_use daily_vent_use daily_rrt_use daily_rescue_hemostasis".split()


def logistic(x, y):
    a = SimpleImputer(strategy="median", add_indicator=True).fit_transform(x)
    a = StandardScaler().fit_transform(a)
    return (
        LogisticRegression(C=10, max_iter=3000, solver="lbfgs")
        .fit(a, y)
        .predict_proba(a)[:, 1]
        .clip(0.005, 0.995)
    )


def clones(g):
    g = g.sort_values(["key", "day_index"]).reset_index(drop=True)
    d = g.day_index
    start = (
        g.day_index.where(g.daily_heparin_use.eq(1)).groupby(g.key).transform("min").fillna(np.inf)
    )
    risk = d.le(start)
    t = d[risk] / 27
    x = pd.DataFrame(dict(t=t, t2=t * t, t3=t**3))
    b = g[base].loc[risk]
    b = b.loc[:, b.isna().mean().le(0.60) & b.nunique().ge(2)]
    lagged = g.groupby("key")[tv].shift().loc[risk]
    y = start[risk].eq(d[risk])
    n = logistic(x, y)
    p = logistic(pd.concat([x, b, lagged], axis=1), y)
    increment = np.ones(len(g))
    increment[risk] = np.where(y, n / p, (1 - n) / (1 - p))
    g["weight"] = np.exp(pd.Series(np.log(increment)).groupby(g.key).cumsum()).clip(0.001, 1000)
    a = pd.concat([g[d < start].assign(arm=0), g[(d < 5) | (start < 5)].assign(arm=1)])
    for arm in [0, 1]:
        ix = a.arm.eq(arm)
        lo, hi = np.percentile(a.loc[ix, "weight"], [5, 95])
        a.loc[ix, "weight"] = a.loc[ix, "weight"].clip(lo, hi)
    return a.reset_index(drop=True)


def fit(a, tag):
    t = a.day_index.to_numpy() / 27
    X = np.column_stack([np.ones(len(a)), a.arm, t, t * t, t**3])
    m = sm.GLM(
        a.event.to_numpy(),
        X,
        family=sm.families.Binomial(link=sm.families.links.CLogLog()),
        freq_weights=a.weight.to_numpy(),
    )
    f = m.fit(tol=1e-12, maxiter=200)
    assert f.converged
    scores = m.score_obs(f.params)
    h = -m.hessian(f.params, observed=True)
    inv = np.linalg.inv(h)
    beta = f.params[1]
    for unit in ["stay_id", "patient_id"]:
        u = pd.DataFrame(scores).groupby(a[unit].to_numpy()).sum().to_numpy()
        n = len(u)
        V = inv @ (u.T @ u) @ inv * (n / (n - 1)) * ((len(a) - 1) / (len(a) - 5))
        se = np.sqrt(V[1, 1])
        rows.append(
            dict(
                **tag,
                cluster=unit,
                n_clusters=n,
                intervals=len(a),
                events=int(a.event.sum()),
                hr=np.exp(beta),
                se=se,
                ci_low=np.exp(beta - 1.96 * se),
                ci_high=np.exp(beta + 1.96 * se),
                p=2 * norm.sf(abs(beta / se))
            )
        )


rows = []
with threadpool_limits(1):
    for c, n in [("mimic", "MIMIC-IV"), ("eicu", "eICU")]:
        w = read(o / (c + "_wide.csv"))
        w["key"] = w.stay_id.astype(str)
        w["gender_num"] = (
            w.gender.astype(str)
            .str.upper()
            .map({"M": 1, "MALE": 1, "1": 1, "F": 0, "FEMALE": 0, "0": 0})
            .fillna(pd.to_numeric(w.gender, errors="coerce"))
        )
        w["baseline_rescue_hemostasis"] = (
            w.filter(regex="^baseline_hemo_(?:ffp|plt|cryo|pcc|vitk|antifib|protamine|fibrinogen|prbc|rfviia)$").max(axis=1).gt(0).astype(float)
        )
        pp = pred[pred.cohort.eq(n)]
        w["pattern"] = w.stay_id.map(pp.set_index("stay_id").predicted_class)
        for y in ["mortality", "bleeding"]:
            keep = w[w["eligible_clean" if y == "mortality" else "eligible_bleeding_clean"].eq(1)]
            assert keep.pattern.notna().all()
            l = read(o / (c + "_" + y + ".csv"))
            l["daily_rescue_hemostasis"] = (
                l.filter(regex="^daily_hemo_(?:ffp|plt|cryo|pcc|vitk|antifib|protamine|fibrinogen|prbc|rfviia)$").max(axis=1).gt(0).astype(float)
            )
            g = l.merge(
                keep[["stay_id", "patient_id", "key", "pattern"] + base],
                on="stay_id",
                validate="m:1",
            )
            a = clones(g)
            for k in [0, 2]:
                v = a if k == 0 else a[a.pattern.eq(k)]
                fit(v, dict(cohort=n, outcome=y, sample="all", pattern=k))
pd.DataFrame(rows).to_csv(Path(sys.argv[3]) / "independent_cluster_check.csv", index=False)
