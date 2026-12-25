__version__ = "2.1.1"
import argparse
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent / "source"))
import ccw_core as core
import _exposure_helpers as exposure

prefix = {"MIMIC-IV": "mimic", "eICU": "eicu"}
from collections import defaultdict
from threadpoolctl import threadpool_limits

TRIM = (0, 0.01, 0.025, 0.05)
GRACE = (1, 2, 3, 4, 5, 7)
DAYS = (0, 1, 2, 4, 5, 7, 14, 21, 27)
tables = defaultdict(list)


def record(table, base, **values):
    tables[table].append({**base, **values})


def normal(b, se):
    return dict(
        hr=np.exp(b),
        ci_low=np.exp(b - 1.96 * se),
        ci_high=np.exp(b + 1.96 * se),
        p=2 * stats.norm.sf(abs(b / se)),
    )


def model(a, X):
    x = X.to_numpy(float)
    u = pd.factorize(a.stay_key)[0]
    y = a.event.to_numpy(float)
    w = a.weight.to_numpy(float)
    b = np.zeros(x.shape[1])
    b[0] = np.log(-np.log1p(-np.average(y, weights=w)))
    ridge = np.eye(len(b)) * 1e-7
    for j in range(100):
        ll, g, h, _ = core.cloglog_loglik_score_info(b, x, y, w)
        step = np.linalg.solve(h + ridge, g)
        while (
            core.cloglog_loglik_score_info(b + step, x, y, w)[0] < ll - 1e-9
            and abs(step).max() > 1e-8
        ):
            step *= 0.5
        b += step
        if abs(step).max() < 1e-7:
            break
    if j == 99:
        raise ArithmeticError("fit failed")
    ll, g, h, s = core.cloglog_loglik_score_info(b, x, y, w)
    if abs(g).max() > 0.0001:
        raise ArithmeticError("nonstationary")
    sc = np.stack([np.bincount(u, w * s * col) for col in x.T], 1)
    infl = sc @ np.linalg.pinv(h + ridge)
    m = len(sc)
    n = len(x)
    return b, (infl.T @ infl) * (m / (m - 1)) * ((n - 1) / (n - len(b)))


def design(a):
    t = a.day_index / 27
    return pd.DataFrame(dict(intercept=1, arm=a.strategy, time=t, time2=t * t, time3=t**3))


def wald(b, V, idx):
    x = b[idx]
    return stats.chi2.sf(x @ np.linalg.solve(V[np.ix_(idx, idx)], x), len(idx))


def estimable(a):
    return not core.event_screen(a)


def interaction(cl, b):
    use = [p for p in (1, 2, 3) if estimable(cl[cl.predicted_class == p])]
    if len(use) < 2:
        return
    a = cl[cl.predicted_class.isin(use)]
    x = design(a)
    for p in use[1:]:
        x["p" + str(p)] = (a.predicted_class == p).astype(int)
        x["z" + str(p)] = x["p" + str(p)] * a.strategy
    beta, V = model(a, x)
    idx = list(range(6, len(beta), 2))
    test = wald(beta, V, idx)
    record(
        "interaction",
        b,
        patterns=" ".join(map(str, use)),
        global_p=test if len(use) == 3 else np.nan,
        test_p=test,
        df=len(idx),
    )
    for i, j in ((2, 1), (2, 3), (3, 1)):
        if i not in use or j not in use:
            continue
        r = np.zeros(len(beta))
        if i != use[0]:
            r[x.columns.get_loc("z" + str(i))] = 1
        if j != use[0]:
            r[x.columns.get_loc("z" + str(j))] = -1
        record("contrasts", b, ratio=f"{i}/{j}", **normal(r @ beta, np.sqrt(r @ V @ r)))


def time_test(a, b):
    x = design(a)
    for col in ("time", "time2", "time3"):
        x["arm_" + col] = x.arm * x[col]
    try:
        beta, V = model(a, x)
        if np.max(np.abs(x.to_numpy() @ beta)) > 19.99:
            raise ArithmeticError("linear predictor reached numerical bound")
        p = wald(beta, V, [5, 6, 7])
    except (ArithmeticError, np.linalg.LinAlgError) as err:
        record("time_test", b, day=0, joint_p=np.nan, reason=str(err))
        return
    for d in (0, 4, 7, 14, 21, 27):
        t = d / 27
        r = np.array([0, 1, 0, 0, 0, t, t * t, t**3])
        record("time_test", b, day=d, joint_p=p, **normal(r @ beta, np.sqrt(r @ V @ r)))


def aj(a, ids, weights, details=False):
    k = ids.max() + 1
    w = np.asarray(weights, float)
    day = a.day_index.to_numpy(int)
    y = a.event.to_numpy()
    z = a.compete.to_numpy()
    if (y + z > 1).any():
        raise ValueError("overlapping endpoints")
    risk = np.bincount(day, w, minlength=28)
    Y = np.bincount(day, w * y, minlength=28)
    Z = np.bincount(day, w * z, minlength=28)
    h = np.divide(Y, risk, out=np.zeros(28), where=risk > 0)
    j = np.divide(Z, risk, out=np.zeros(28), where=risk > 0)
    S = 1.0
    F = 0.0
    dS = np.zeros(k)
    dF = dS.copy()
    curve = []
    for t in range(28):
        ix = day == t
        if risk[t]:
            dh = np.bincount(ids[ix], w[ix] * (y[ix] - h[t]) / risk[t], minlength=k)
            dj = np.bincount(ids[ix], w[ix] * (z[ix] - j[t]) / risk[t], minlength=k)
            dF = dF + S * dh + dS * h[t]
            F += S * h[t]
            dS = dS * (1 - h[t] - j[t]) - S * (dh + dj)
            S *= 1 - h[t] - j[t]
        if details:
            curve.append(
                dict(
                    day=t,
                    at_risk=ix.sum(),
                    events=y[ix].sum(),
                    competing=z[ix].sum(),
                    risk=F,
                    se=np.linalg.norm(dF),
                    remaining=S,
                )
            )
    if not (-1e-10 <= F <= 1 + 1e-10):
        raise ValueError("invalid incidence")
    return F, dF, curve


def absolute(a, b):
    ids = pd.factorize(a.stay_key)[0]
    n = ids.max() + 1
    for weighted in [False, True]:
        deriv = []
        f = []
        out = {}
        for g in [0, 1]:
            mask = a.strategy.eq(g)
            u = a[mask]
            w = u.weight.to_numpy() if weighted else np.ones(len(u))
            F, dF, curve = aj(u, ids[mask], w, True)
            dF = np.pad(dF, (0, n - len(dF))) * np.sqrt(n / (n - 1))
            km = aj(u.assign(compete=0), ids[mask], w, True)[2]
            adj = np.sqrt(n / (n - 1))
            for row, kr in zip(curve, km):
                row["se"] *= adj
                record(
                    "curves",
                    b,
                    weighted=weighted,
                    arm=g,
                    km=1 - kr["risk"],
                    km_se=kr["se"] * adj,
                    **row,
                )
            out.update(
                {
                    f"n{g}": u.stay_key.nunique(),
                    f"events{g}": int(u.event.sum()),
                    f"competing{g}": int(u.compete.sum()),
                    f"days{g}": len(u),
                    f"risk{g}": F,
                    f"se{g}": np.linalg.norm(dF),
                    f"last_day{g}": u.day_index.max(),
                }
            )
            deriv.append(dF)
            f.append(F)
        rd = f[1] - f[0]
        se = np.linalg.norm(deriv[1] - deriv[0])
        record(
            "absolute",
            b,
            weighted=weighted,
            **out,
            rd=rd,
            se=se,
            lo=rd - 1.96 * se,
            hi=rd + 1.96 * se,
        )


def describe(x):
    return dict(
        zip(
            ("min", "p01", "p05", "p25", "p50", "p75", "p95", "p99", "max"),
            np.quantile(x, [0, 0.01, 0.05, 0.25, 0.5, 0.75, 0.95, 0.99, 1]),
        )
    )


def ess(w):
    return w.sum() ** 2 / (w @ w)


def probabilities(l, scheme, b=None):
    data, lag = core.add_lagged_history(
        l, scheme.time_varying, 0.99 if scheme.common_across_cohorts else 0.8
    )
    r = data[data.at_risk_for_initiation == 1].copy()
    r["t"] = r.day_index / 27
    r["t2"] = r.t**2
    r["t3"] = r.t**3
    base = core.select_features(r, scheme.baseline, scheme.max_missing)
    t = ["t", "t2", "t3"]
    for role, features in [("num", t), ("den", t + base + lag)]:
        m = core.probability_model(features).fit(r[features], r.init_today)
        p = m.predict_proba(r[features])[:, 1]
        r[role] = p
        r[role + "c"] = p.clip(0.005, 0.995)
        if b is not None:
            record(
                "probabilities",
                b,
                role=role,
                variables=" ".join(features),
                rows=len(r),
                patients=r.stay_key.nunique(),
                below=sum(p < 0.005),
                above=sum(p > 0.995),
                patients_clipped=r.loc[(p < 0.005) | (p > 0.995), "stay_key"].nunique(),
                **describe(p),
            )
    for suf, out in [("", "raw"), ("c", "path")]:
        p = r["num" + suf].clip(1e-15, 1 - 1e-15)
        q = r["den" + suf].clip(1e-15, 1 - 1e-15)
        rat = np.where(r.init_today == 1, p / q, (1 - p) / (1 - q))
        r[out] = pd.Series(rat, index=r.index).groupby(r.stay_key, sort=False).cumprod()
    a = l[["stay_key", "day_index", "predicted_class", "init_day", "event", "compete"]].merge(
        r[["stay_key", "day_index", "raw", "path"]], how="left", validate="1:1"
    )
    a[["raw", "path"]] = a.groupby("stay_key", sort=False)[["raw", "path"]].ffill()
    if a[["raw", "path"]].isna().any().any():
        raise ValueError("missing path weight")
    a["raw_weight"] = a.path.clip(0.001, 1000)
    return a, base


def clone(a, g):
    return pd.concat(
        [
            a[a.init_day.isna() | (a.day_index < a.init_day)].assign(strategy=0),
            a[(a.init_day < g) | (a.day_index < g)].assign(strategy=1),
        ],
        ignore_index=True,
    )


def diagnostics(a, b):
    for arm, z in a.groupby("strategy"):
        for stage, x in [
            ("before_probability_limits", z.raw),
            ("before_weight_limits", z.path),
            ("before_percentiles", z.raw_weight),
            ("analysis", z.weight),
        ]:
            extreme = (x > 10) | (x < 0.1)
            record(
                "weights",
                b,
                arm=arm,
                stage=stage,
                rows=len(z),
                patients=z.stay_key.nunique(),
                below_point_one=sum(x < 0.1),
                above_ten=sum(x > 10),
                people_extreme=z.loc[extreme, "stay_key"].nunique(),
                hard_limited=sum(z.path != z.raw_weight),
                percentile_limited=sum(z.weight != z.raw_weight),
                mean=x.mean(),
                sd=x.std(),
                **describe(x),
            )
        final = z.sort_values("day_index").groupby("stay_key").tail(1)
        record("last_weight", b, arm=arm, n=len(final), ess=ess(final.weight.to_numpy()))
        for d in DAYS:
            risk = z[z.day_index == d]
            n = len(risk)
            assert n == risk.stay_key.nunique()
            if arm and d >= 5:
                assert (risk.init_day < 5).all()
            v = ess(risk.weight.to_numpy()) if n else np.nan
            assert n == 0 or v <= n + 1e-6
            record("ess", b, arm=arm, day=d, n=n, ess=v)


def add_events(w, l, y):
    a = l.copy()
    assert a.event.isin([0, 1]).all()
    assert np.allclose(a.tstart, a.day_index)
    assert (a.tstop <= a.day_index + 1 + 1e-9).all()
    a["compete"] = a.live_discharge.astype(int) + a.competing_death.astype(int)
    if y == "mortality":
        assert a.competing_death.sum() == 0
    assert (a.event + a.compete).le(1).all()
    z = a.groupby("stay_key")
    assert (z.day_index.min() == 0).all() and (z.day_index.max() + 1 == z.size()).all()
    assert (z.event.sum() + z.compete.sum()).le(1).all()
    assert ((a.event + a.compete == 0) | (a.day_index == z.day_index.transform("max"))).all()
    assert set(a.stay_key) == set(w.stay_key)
    w = w.assign(observed=w.stay_key.map(z.event.sum()), comp=w.stay_key.map(z.compete.sum()))
    assert a.event.sum() == w.observed.sum() and a.compete.sum() == w.comp.sum()
    return w, a


def fit_grid(w, l, b, scheme, graces, trims, full=False):
    a, features = probabilities(l, scheme, b if full else None)
    if b["family"] == "core" and 5 in graces:
        risk = l[l.at_risk_for_initiation == 1]
        baseline = core.select_features(risk, scheme.baseline, scheme.max_missing)
        daily = core.select_features(
            l, scheme.time_varying, 0.99 if scheme.common_across_cohorts else 0.8
        )
        record(
            "features",
            b,
            scheme=scheme.name,
            baseline=" ".join(baseline),
            daily=" ".join(daily),
        )
    for g in graces:
        u = clone(a, g)
        for t in trims:
            z = core.trim_weights(u, t, 1 - t)[0]
            key = dict(**b, scheme=scheme.name, grace=g, trim=t)
            primary = full and g == 5 and t == 0.05
            if full and g == 5:
                diagnostics(z, key)
            plot = (
                b["family"] == "core"
                and scheme.name == "harmonized_primary"
                and g in (2, 3, 4, 5)
                and t in (0.01, 0.05)
            )
            if primary:
                interaction(z, key)
                zz = z.loc[z.day_index.isin(DAYS)].merge(
                    w[["stay_key"] + features], on="stay_key", validate="m:1"
                )
                for day, q in zz.groupby("day_index"):
                    for col in features:
                        (m0, s0), (m1, s1) = [
                            core.weighted_stats(v[col], v.weight) for _, v in q.groupby("strategy")
                        ]
                        sd = np.sqrt((s0 + s1) / 2)
                        (a0, v0), (a1, v1) = [
                            core.weighted_stats(v[col], pd.Series(1.0, index=v.index))
                            for _, v in q.groupby("strategy")
                        ]
                        sdu = np.sqrt((v0 + v1) / 2)
                        record(
                            "balance",
                            key,
                            day=day,
                            variable=col,
                            mean0=m0,
                            mean1=m1,
                            smd=(m1 - m0) / sd if sd > 0 else np.nan,
                            unweighted_smd=(a1 - a0) / sdu if sdu > 0 else np.nan,
                        )
            for p in (0, 1, 2, 3):
                sub = z if not p else z[z.predicted_class == p]
                pat = w if not p else w[w.predicted_class == p]
                k = dict(**key, pattern=p)
                fit = core.fit_effect(sub)
                record(
                    "effects",
                    k,
                    n=len(pat),
                    early=pat.init_day.lt(g).sum(),
                    observed=pat.observed.sum(),
                    unique_retained=sub.loc[sub.event == 1, "stay_key"].nunique(),
                    **fit,
                )
                if plot and estimable(sub) and (primary or p in (0, 2)):
                    absolute(sub, k)
                if primary:
                    if estimable(sub):
                        time_test(sub, k)
                        beta, V = model(sub, design(sub))
                        np.testing.assert_allclose(
                            [np.exp(beta[1]), np.exp(beta[1] - 1.96 * np.sqrt(V[1, 1]))],
                            [fit["hr"], fit["ci_low"]],
                            rtol=1e-6,
                        )
                    for group, pat2 in pat.groupby(pat.init_day.lt(5)):
                        record(
                            "observed",
                            k,
                            started_by_120h=group,
                            n=len(pat2),
                            events=pat2.observed.sum(),
                            fraction=pat2.observed.mean(),
                        )
            if primary:
                print(key, tables["effects"][-4]["hr"], flush=True)


def save(out):
    out.mkdir(parents=True, exist_ok=True)
    for name, x in tables.items():
        pd.DataFrame(x).to_csv(out / (name + ".csv"), index=False)


def run(args):
    pred = core.read_csv(args.predictions)
    for n in args.cohorts:
        k = prefix[n]
        for y in args.outcomes:
            w, l = core.load_cohort(
                n,
                dict(wide=args.data / (k + "_wide.csv"), long=args.data / (k + "_" + y + ".csv")),
                pred,
            )
            wsource, lsource = w, l
            eligible = w["eligible_clean" if y == "mortality" else "eligible_bleeding_clean"]
            w = w[eligible.astype(int) == 1].copy()
            l = l[l.stay_key.isin(w.stay_key)].copy()
            if w.predicted_class.isna().any():
                raise ValueError("missing assignment")
            if len(w) == 0 or w.days_to_discharge.isna().any():
                raise ValueError("check discharge times")
            if not ((l.tstop > l.tstart) & (l.tstop <= 28)).all():
                raise ValueError("invalid daily interval")
            if l.duplicated(["stay_key", "day_index"]).any():
                raise ValueError("duplicated days")
            mode = "daily_as_recorded"
            w0, l0, _ = exposure.prepare_exposure(w, l, mode)
            w0, l0 = add_events(w0, l0, y)
            b = dict(cohort=n, outcome=y)
            if args.private is not None:
                args.private.mkdir(parents=True, exist_ok=True)
                w0.to_csv(args.private / (k + "_" + y + "_analytic.csv"), index=False)
            if args.extras:
                from extra import supplement

                supplement(w0, l0, b, record, probabilities, clone)
                if n == "eICU":
                    mask = wsource.eligible_replay.eq(1) & wsource.nonpositive_followup.eq(0)
                    if y == "bleeding":
                        mask &= wsource.bleeding_at_zero.eq(0)
                    snap = wsource[mask].copy()
                    x = lsource[lsource.stay_key.isin(snap.stay_key)].copy()
                    x["live_discharge"] = x.live_discharge + x.unknown_disposition
                    snap, x, _ = exposure.prepare_exposure(snap, x, "daily_as_recorded")
                    snap, x = add_events(snap, x, y)
                    for label, ww, ll in [
                        ("unknown_as_live_discharge", snap, x),
                        (
                            "exclude_conflicting_status",
                            w0[w0.hospital_status_conflict.eq(0)],
                            l0,
                        ),
                    ]:
                        ll = ll[ll.stay_key.isin(ww.stay_key)].copy()
                        a, _ = probabilities(ll, core.SCHEMES[1])
                        zz = core.trim_weights(clone(a, 5), 0.05, 0.95)[0]
                        for pattern in [0, 2]:
                            pat = ww if pattern == 0 else ww[ww.predicted_class.eq(pattern)]
                            sub = zz if pattern == 0 else zz[zz.predicted_class.eq(pattern)]
                            record(
                                "additional",
                                b,
                                analysis=label,
                                pattern=pattern,
                                grace=5,
                                trim=0.05,
                                original_n=len(w0),
                                n=len(pat),
                                early=pat.init_day.lt(5).sum(),
                                observed=pat.observed.sum(),
                                **core.fit_effect(sub),
                            )
                save(args.out)
                continue
            key = dict(**b, family="core", restriction="all")
            fit_grid(w0, l0, key, core.SCHEMES[1], (5,), TRIM, True)
            save(args.out)
            if args.full:
                for scheme in core.SCHEMES:
                    fit_grid(
                        w0,
                        l0,
                        key,
                        scheme,
                        [g for g in GRACE if g != 5 or scheme.name != "harmonized_primary"],
                        TRIM,
                    )
                for r in [
                    "no_baseline_hemostasis",
                    "no_early_hemostasis",
                    "sic_ge5",
                    "platelet_lt100",
                ] + (["hospital_common_support"] if n == "eICU" else []):
                    ww, ll = exposure.apply_restriction(w0, l0, r)
                    if len(ww) >= 200:
                        fit_grid(
                            ww,
                            ll,
                            dict(**b, family="restriction", restriction=r),
                            core.SCHEMES[1],
                            GRACE,
                            (0.01,),
                        )
                for r in ("exact_new_user", "exact_valid_new_user"):
                    ww, ll, _ = exposure.prepare_exposure(w, l, r)
                    start = ll.stay_key.map(ww.set_index("stay_key").time_to_heparin_start_days)
                    ll["daily_heparin_use"] = (
                        start.ge(ll.day_index) & start.lt(ll.tstop)
                    ).astype(int)
                    ll = exposure.recompute_initiation(ll)
                    ww["init_day"] = ww.stay_key.map(ll.groupby("stay_key").init_day.first())
                    ww, ll = add_events(ww, ll, y)
                    fit_grid(
                        ww,
                        ll,
                        dict(**b, family="exposure", restriction=r),
                        core.SCHEMES[1],
                        GRACE,
                        (0.01,),
                    )
                save(args.out)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    for name in ["data", "predictions", "out"]:
        ap.add_argument(name, type=Path)
    ap.add_argument("--cohorts", nargs="+", choices=prefix, default=list(prefix))
    ap.add_argument("--outcomes", nargs="+", default=["mortality", "bleeding"])
    ap.add_argument("--private", type=Path)
    ap.add_argument("--extras", action="store_true")
    ap.add_argument("--full", action="store_true")
    with threadpool_limits(1):
        run(ap.parse_args())
