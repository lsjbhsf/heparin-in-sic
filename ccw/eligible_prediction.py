__version__ = "2.1.2"
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from sklearn.metrics import balanced_accuracy_score, roc_auc_score
from sklearn.model_selection import StratifiedKFold
from threadpoolctl import threadpool_limits

import revised_ccw as cc
import rebuild_baseline_trajectory_model as rf


def fit(x, y):
    model = rf.make_estimator().set_params(n_jobs=1, estimator__model__n_jobs=4)
    return model.fit(x, y)


def main(inputs, labels, panels, previous, output):
    old = pd.read_csv(previous, low_memory=False)
    cohorts, flow = {}, []
    for name, stem in cc.prefix.items():
        cfg = rf.COHORTS[name]
        a = rf.prepare_cohort(name, dict(wide=inputs / cfg["wide"].name,
                                         labels=labels / cfg["labels"].name))
        w = pd.read_csv(panels / (stem + "_wide.csv"), low_memory=False)
        w["stay_key"] = rf.normalize_id(w.stay_id)
        w = w.set_index("stay_key", verify_integrity=True).loc[a.stay_key].reset_index()
        reference = old[old.cohort == name].copy()
        reference.index = rf.normalize_id(reference.stay_id)
        reference = reference.loc[a.stay_key]
        assert np.array_equal(a.observed_class.fillna(-1), reference.observed_class.fillna(-1))
        a["original_pattern"] = reference.predicted_class.to_numpy()
        labeled = a.observed_class.isin(rf.CLASSES)
        eligible = w.eligible_clean.eq(1)
        assert eligible.equals(w.eligible_bleeding_clean.eq(1))
        pre = w.eligible_replay.eq(0)
        short = ~pre & w.nonpositive_followup.eq(1)
        unknown = ~pre & ~short & w.unknown_status.eq(1)
        assert (eligible == ~(pre | short | unknown)).all()
        flow.append(dict(cohort=name, labeled=labeled.sum(), prior=(labeled & pre).sum(),
                         nonpositive=(labeled & short).sum(), unknown=(labeled & unknown).sum(),
                         retained=(labeled & eligible).sum(), n=eligible.sum()))
        cohorts[name] = a.loc[eligible].copy().reset_index(drop=True)

    features = [f for f in rf.CANDIDATE_FEATURES
                if max(a[f].isna().mean() for a in cohorts.values()) <= .95]
    dev = cohorts["MIMIC-IV"]
    known = dev.observed_class.isin(rf.CLASSES)
    x = dev.loc[known, features].reset_index(drop=True)
    y = dev.loc[known, "observed_class"].to_numpy(int)
    folds = StratifiedKFold(5, shuffle=True, random_state=rf.RANDOM_STATE)
    held = np.zeros((len(y), len(rf.CLASSES)))
    for tr, va in folds.split(x, y):
        model = fit(x.iloc[tr], y[tr])
        held[va] = rf.align_proba(model, x.iloc[va])
    final = fit(x, y)
    estimates = []
    for record in flow:
        name = record["cohort"]
        stem = cc.prefix[name]
        a = cohorts[name]
        p = rf.align_proba(final, a[features])
        if name == "MIMIC-IV":
            p[known.to_numpy()] = held
        valid = a.observed_class.isin(rf.CLASSES).to_numpy()
        truth = a.observed_class[valid].to_numpy(int)
        assignment = rf.CLASSES[p.argmax(axis=1)]
        record.update(macro_auc=roc_auc_score(truth, p[valid], multi_class="ovr"),
                      balanced_accuracy=balanced_accuracy_score(truth, assignment[valid]),
                      changed=int((assignment != a.original_pattern).sum()))
        result = a[["cohort", "stay_id"]].copy()
        result["predicted_class"] = assignment
        for k in rf.CLASSES:
            result["prob_class_" + str(k)] = p[:, k - 1]
        for outcome in ["mortality", "bleeding"]:
            paths = dict(wide=panels / (stem + "_wide.csv"),
                         long=panels / (stem + "_" + outcome + ".csv"))
            w, l = cc.core.load_cohort(name, paths, result)
            w = w[w.eligible_clean == 1].copy()
            assert len(w) == len(a) and w.predicted_class.notna().all()
            l = l[l.stay_key.isin(w.stay_key)].copy()
            w, l, _ = cc.exposure.prepare_exposure(w, l, "daily_as_recorded")
            w, l = cc.add_events(w, l, outcome)
            history, _ = cc.probabilities(l, cc.core.SCHEMES[1])
            z = cc.core.trim_weights(cc.clone(history, 5), .05, .95)[0]
            for k in rf.CLASSES:
                group = w[w.predicted_class.eq(k)]
                estimates.append(dict(cohort=name, outcome=outcome, pattern=k,
                                      n=len(group), observed=group.observed.sum(),
                                      **cc.core.fit_effect(z[z.predicted_class.eq(k)])))
    pd.DataFrame(flow).to_csv(output / "eligible_prediction.csv", index=False)
    pd.DataFrame(estimates).to_csv(output / "eligible_pattern_effects.csv", index=False)


if __name__ == "__main__":
    with threadpool_limits(1):
        main(*map(Path, sys.argv[1:]))
