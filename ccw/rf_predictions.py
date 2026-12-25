__version__ = "2.1.0"
import sys
from pathlib import Path
import numpy as np, pandas as pd
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import balanced_accuracy_score, roc_auc_score

sys.path.insert(0, str(Path(__file__).resolve().parent / "source"))
import rebuild_baseline_trajectory_model as m


def main(data, labels, out):
    ds = {
        n: m.prepare_cohort(
            n, dict(wide=data / cfg["wide"].name, labels=labels / cfg["labels"].name)
        )
        for n, cfg in m.COHORTS.items()
    }
    features = [
        c for c in m.CANDIDATE_FEATURES if max(t[c].isna().mean() for t in ds.values()) <= 0.95
    ]
    a = ds["MIMIC-IV"]
    mask = a.observed_class.isin(m.CLASSES)
    x = a.loc[mask, features].reset_index(drop=True)
    y = a.loc[mask, "observed_class"].astype(int).to_numpy()
    print(len(x), features, flush=True)
    oof = np.zeros((len(x), 3))
    for i, (tr, va) in enumerate(
        StratifiedKFold(5, shuffle=True, random_state=m.RANDOM_STATE).split(x, y)
    ):
        mod = (
            m.make_estimator()
            .set_params(n_jobs=1, estimator__model__n_jobs=4)
            .fit(x.iloc[tr], y[tr])
        )
        oof[va] = m.align_proba(mod, x.iloc[va])
        print("fold", i, flush=True)
    final = m.make_estimator().set_params(n_jobs=1, estimator__model__n_jobs=4).fit(x, y)
    rows = []
    for name, a in ds.items():
        p = m.align_proba(final, a[features])
        if name == "MIMIC-IV":
            p[mask.to_numpy()] = oof
        y = a.observed_class
        v = y.isin(m.CLASSES)
        pred = m.CLASSES[p.argmax(1)]
        print(
            name,
            pd.Series(pred).value_counts().to_dict(),
            balanced_accuracy_score(y[v], pred[v]),
            roc_auc_score(y[v], p[v], multi_class="ovr"),
            flush=True,
        )
        rows.append(
            a[["cohort", "stay_id", "observed_class"]].assign(
                predicted_class=pred, **{f"prob_class_{i+1}": p[:, i] for i in range(3)}
            )
        )
    out.parent.mkdir(parents=True, exist_ok=True)
    pd.concat(rows).to_csv(out, index=False)


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
