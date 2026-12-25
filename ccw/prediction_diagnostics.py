from __future__ import annotations
__version__ = "2.1.0"
import json
import math
from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.api as sm
from sklearn.calibration import CalibratedClassifierCV, calibration_curve
from sklearn.compose import ColumnTransformer
from sklearn.ensemble import RandomForestClassifier
from sklearn.impute import SimpleImputer
from sklearn.inspection import permutation_importance
from sklearn.metrics import (
    accuracy_score,
    balanced_accuracy_score,
    confusion_matrix,
    f1_score,
    log_loss,
    precision_score,
    recall_score,
    roc_auc_score,
    roc_curve,
)
from sklearn.model_selection import StratifiedKFold
from sklearn.pipeline import Pipeline
from statsmodels.stats.proportion import proportion_confint
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent / "source"))
from rebuild_baseline_trajectory_model import CANDIDATE_FEATURES as MODEL_FEATURES

TARGET, SOURCE, OUT = map(Path, sys.argv[1:])
OUT.mkdir(parents=True, exist_ok=True)
RANDOM_STATE = 20260819
CLASSES = np.array([1, 2, 3], dtype=int)
CANDIDATE_FEATURES = [
    "plt_min",
    "pt_max",
    "temp_max",
    "inr_max",
    "ptt_max",
    "anchor_age",
    "bun_max",
    "aniongap_max",
    "wbc_max",
    "glucose_max",
    "hr_max",
    "hgb_min",
    "cr_max",
    "sbp_min",
    "bicarb_min",
    "map_min",
    "sofa_at_onset",
    "rr_max",
    "spo2_min",
    "vent_use_baseline",
    "gender",
    "vaso_use_baseline",
    "positive_culture_baseline",
    "rrt_use_baseline",
]
COHORTS = {
    "MIMIC-IV": {
        "wide": TARGET / "mimic_patient_level_all.csv",
        "labels": SOURCE / "mimic_SIC_Phenotypes_k3_3dots96h_all.csv",
    },
    "eICU": {
        "wide": TARGET / "eicu_patient_level_all.csv",
        "labels": SOURCE / "eicu_SIC_Phenotypes_k3_3dots96h_all.csv",
    },
}


def read_csv(path: Path) -> pd.DataFrame:
    for encoding in ("utf-8-sig", "gbk", "utf-8"):
        try:
            return pd.read_csv(path, encoding=encoding, low_memory=False)
        except UnicodeDecodeError:
            continue
    raise UnicodeError(f"Unable to decode {path}")


def normalize_id(series: pd.Series) -> pd.Series:
    out = series.astype("string").str.strip()
    return out.str.replace("\\.0$", "", regex=True)


def prepare_cohort(name: str, cfg: dict[str, Path]) -> pd.DataFrame:
    wide = read_csv(cfg["wide"])
    labels = read_csv(cfg["labels"])
    wide["stay_key"] = normalize_id(wide["stay_id"])
    labels["stay_key"] = normalize_id(labels["stay_id"])
    labels = labels[["stay_key", "Final_Clinical_Class"]].rename(
        columns={"Final_Clinical_Class": "observed_class"}
    )
    labels["observed_class"] = pd.to_numeric(labels["observed_class"], errors="coerce")
    merged = wide.merge(labels, on="stay_key", how="left", validate="one_to_one")
    merged["cohort"] = name
    merged["gender"] = (
        merged["gender"]
        .astype("string")
        .str.upper()
        .map({"M": 1.0, "MALE": 1.0, "1": 1.0, "F": 0.0, "FEMALE": 0.0, "0": 0.0})
        .fillna(pd.to_numeric(merged["gender"], errors="coerce"))
    )
    for feature in CANDIDATE_FEATURES:
        merged[feature] = pd.to_numeric(merged[feature], errors="coerce")
    return merged


def make_estimator() -> CalibratedClassifierCV:
    base = Pipeline(
        steps=[
            ("imputer", SimpleImputer(strategy="median", add_indicator=True)),
            (
                "model",
                RandomForestClassifier(
                    n_estimators=800,
                    max_features="sqrt",
                    min_samples_leaf=5,
                    class_weight="balanced_subsample",
                    random_state=RANDOM_STATE,
                    n_jobs=1,
                ),
            ),
        ]
    )
    return CalibratedClassifierCV(estimator=base, method="sigmoid", cv=3, n_jobs=1)


def align_proba(model: CalibratedClassifierCV, x: pd.DataFrame) -> np.ndarray:
    raw = model.predict_proba(x)
    out = np.zeros((len(x), len(CLASSES)), dtype=float)
    for idx, cls in enumerate(model.classes_):
        out[:, np.where(CLASSES == int(cls))[0][0]] = raw[:, idx]
    return out


def select_thresholds(y: np.ndarray, p: np.ndarray) -> dict[int, float]:
    thresholds: dict[int, float] = {}
    for j, cls in enumerate(CLASSES):
        binary = (y == cls).astype(int)
        fpr, tpr, candidate = roc_curve(binary, p[:, j])
        finite = np.isfinite(candidate)
        j_stat = tpr[finite] - fpr[finite]
        thresholds[int(cls)] = float(candidate[finite][int(np.argmax(j_stat))])
    return thresholds


def wilson(successes: int, total: int) -> tuple[float, float]:
    if total == 0:
        return (math.nan, math.nan)
    low, high = proportion_confint(successes, total, alpha=0.05, method="wilson")
    return (float(low), float(high))


def one_vs_rest_metrics(
    cohort: str, y: np.ndarray, p: np.ndarray, thresholds: dict[int, float]
) -> list[dict[str, float | int | str]]:
    rows: list[dict[str, float | int | str]] = []
    for j, cls in enumerate(CLASSES):
        truth = (y == cls).astype(int)
        pred = (p[:, j] >= thresholds[int(cls)]).astype(int)
        tn, fp, fn, tp = confusion_matrix(truth, pred, labels=[0, 1]).ravel()
        sens = tp / (tp + fn) if tp + fn else math.nan
        spec = tn / (tn + fp) if tn + fp else math.nan
        ppv = tp / (tp + fp) if tp + fp else math.nan
        npv = tn / (tn + fn) if tn + fn else math.nan
        sens_l, sens_u = wilson(int(tp), int(tp + fn))
        spec_l, spec_u = wilson(int(tn), int(tn + fp))
        rows.append(
            {
                "cohort": cohort,
                "class": int(cls),
                "threshold_from_MIMIC_OOF": thresholds[int(cls)],
                "n": len(y),
                "prevalence": float(truth.mean()),
                "auc_ovr": float(roc_auc_score(truth, p[:, j])),
                "sensitivity": sens,
                "sensitivity_ci_low": sens_l,
                "sensitivity_ci_high": sens_u,
                "specificity": spec,
                "specificity_ci_low": spec_l,
                "specificity_ci_high": spec_u,
                "ppv": ppv,
                "npv": npv,
                "tp": int(tp),
                "fp": int(fp),
                "tn": int(tn),
                "fn": int(fn),
            }
        )
    return rows


def ece_binary(y: np.ndarray, p: np.ndarray, bins: int = 10) -> float:
    edges = np.linspace(0.0, 1.0, bins + 1)
    result = 0.0
    for lo, hi in zip(edges[:-1], edges[1:]):
        take = (p >= lo) & (p < hi if hi < 1 else p <= hi)
        if take.any():
            result += take.mean() * abs(float(y[take].mean()) - float(p[take].mean()))
    return result


def calibration_stats(y: np.ndarray, p: np.ndarray) -> tuple[float, float]:
    eps = 1e-06
    logit = np.log(np.clip(p, eps, 1 - eps) / np.clip(1 - p, eps, 1 - eps))
    try:
        fit = sm.Logit(y, sm.add_constant(logit)).fit(disp=0)
        return (float(fit.params[0]), float(fit.params[1]))
    except Exception:
        return (math.nan, math.nan)


def overall_metrics(cohort: str, y: np.ndarray, p: np.ndarray) -> dict[str, float | int | str]:
    pred = CLASSES[np.argmax(p, axis=1)]
    onehot = np.eye(len(CLASSES))[y.astype(int) - 1]
    return {
        "cohort": cohort,
        "n_with_observed_trajectory": int(len(y)),
        "macro_auc_ovr": float(
            roc_auc_score(y, p, labels=CLASSES, multi_class="ovr", average="macro")
        ),
        "weighted_auc_ovr": float(
            roc_auc_score(y, p, labels=CLASSES, multi_class="ovr", average="weighted")
        ),
        "accuracy": float(accuracy_score(y, pred)),
        "balanced_accuracy": float(balanced_accuracy_score(y, pred)),
        "macro_f1": float(f1_score(y, pred, average="macro")),
        "macro_recall": float(recall_score(y, pred, average="macro")),
        "macro_precision": float(precision_score(y, pred, average="macro", zero_division=0)),
        "log_loss": float(log_loss(y, p, labels=CLASSES)),
        "multiclass_brier_mean": float(np.mean(np.sum((onehot - p) ** 2, axis=1))),
    }


def bootstrap_overall(
    cohort: str, y: np.ndarray, p: np.ndarray, reps: int = 1000
) -> list[dict[str, float | str]]:
    rng = np.random.default_rng(RANDOM_STATE + len(y))
    stats: dict[str, list[float]] = {
        "macro_auc_ovr": [],
        "balanced_accuracy": [],
        "macro_f1": [],
        "multiclass_brier_mean": [],
    }
    n = len(y)
    for _ in range(reps):
        idx = rng.integers(0, n, n)
        if len(np.unique(y[idx])) < 3:
            continue
        row = overall_metrics(cohort, y[idx], p[idx])
        for key in stats:
            stats[key].append(float(row[key]))
    rows: list[dict[str, float | str]] = []
    for key, values in stats.items():
        rows.append(
            {
                "cohort": cohort,
                "metric": key,
                "estimate": float(overall_metrics(cohort, y, p)[key]),
                "ci_low": float(np.quantile(values, 0.025)),
                "ci_high": float(np.quantile(values, 0.975)),
                "bootstrap_reps": len(values),
            }
        )
    return rows


def decision_curve_rows(
    cohort: str, y: np.ndarray, p: np.ndarray
) -> list[dict[str, float | int | str]]:
    rows: list[dict[str, float | int | str]] = []
    n = len(y)
    for j, cls in enumerate(CLASSES):
        truth = (y == cls).astype(int)
        prevalence = float(truth.mean())
        for threshold in np.arange(0.05, 0.81, 0.01):
            pred = p[:, j] >= threshold
            tp = int(((truth == 1) & pred).sum())
            fp = int(((truth == 0) & pred).sum())
            odds = threshold / (1 - threshold)
            rows.append(
                {
                    "cohort": cohort,
                    "class": int(cls),
                    "threshold": float(threshold),
                    "model_net_benefit": tp / n - fp / n * odds,
                    "treat_all_net_benefit": prevalence - (1 - prevalence) * odds,
                    "treat_none_net_benefit": 0.0,
                }
            )
    return rows


def main() -> None:
    cohorts = {name: prepare_cohort(name, cfg) for name, cfg in COHORTS.items()}
    missing = pd.DataFrame(
        {name: df[CANDIDATE_FEATURES].isna().mean() for name, df in cohorts.items()}
    )
    missing.index.name = "feature"
    missing.to_csv(OUT / "feature_missingness.csv")
    features = [f for f in MODEL_FEATURES if missing.loc[f].le(0.95).all()]
    excluded = [f for f in CANDIDATE_FEATURES if f not in features]
    mimic = cohorts["MIMIC-IV"]
    labeled_mask = mimic["observed_class"].isin(CLASSES)
    x = mimic.loc[labeled_mask, features].reset_index(drop=True)
    y = mimic.loc[labeled_mask, "observed_class"].astype(int).to_numpy()
    outer = StratifiedKFold(n_splits=5, shuffle=True, random_state=RANDOM_STATE)
    oof = np.zeros((len(y), len(CLASSES)), dtype=float)
    fold_models: list[CalibratedClassifierCV] = []
    importance_rows: list[dict[str, float | int | str]] = []
    for fold, (train_idx, valid_idx) in enumerate(outer.split(x, y), start=1):
        model = make_estimator()
        model.fit(x.iloc[train_idx], y[train_idx])
        oof[valid_idx] = align_proba(model, x.iloc[valid_idx])
        fold_models.append(model)
        perm = permutation_importance(
            model,
            x.iloc[valid_idx],
            y[valid_idx],
            scoring="roc_auc_ovr",
            n_repeats=3,
            random_state=RANDOM_STATE + fold,
            n_jobs=4,
        )
        for feature, mean, sd in zip(features, perm.importances_mean, perm.importances_std):
            importance_rows.append(
                {"fold": fold, "feature": feature, "auc_decrease_mean": mean, "auc_decrease_sd": sd}
            )
        print(f"Completed outer fold {fold}/5", flush=True)
    thresholds = select_thresholds(y, oof)
    final_model = make_estimator()
    final_model.fit(x, y)
    metric_rows: list[dict[str, float | int | str]] = []
    ci_rows: list[dict[str, float | str]] = []
    class_rows: list[dict[str, float | int | str]] = []
    calibration_rows: list[dict[str, float | int | str]] = []
    dca_rows: list[dict[str, float | int | str]] = []
    prediction_frames: list[pd.DataFrame] = []
    calibration_payload: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    for cohort_name, df in cohorts.items():
        p_all = align_proba(final_model, df[features])
        if cohort_name == "MIMIC-IV":
            positions = np.flatnonzero(labeled_mask.to_numpy())
            p_all[positions] = oof
        pred = CLASSES[np.argmax(p_all, axis=1)]
        if cohort_name == "MIMIC-IV":
            prediction_source = np.where(
                labeled_mask.to_numpy(), "5-fold out-of-fold", "final MIMIC-only model"
            )
        else:
            prediction_source = np.repeat("final MIMIC-only model", len(df))
        out = pd.DataFrame(
            {
                "cohort": cohort_name,
                "stay_id": df["stay_id"].astype("string"),
                "observed_class": df["observed_class"],
                "predicted_class": pred,
                "prob_class_1": p_all[:, 0],
                "prob_class_2": p_all[:, 1],
                "prob_class_3": p_all[:, 2],
                "prediction_source": prediction_source,
            }
        )
        prediction_frames.append(out)
        valid = df["observed_class"].isin(CLASSES).to_numpy()
        y_eval = df.loc[valid, "observed_class"].astype(int).to_numpy()
        p_eval = p_all[valid]
        metric_rows.append(overall_metrics(cohort_name, y_eval, p_eval))
        ci_rows.extend(bootstrap_overall(cohort_name, y_eval, p_eval))
        class_rows.extend(one_vs_rest_metrics(cohort_name, y_eval, p_eval, thresholds))
        dca_rows.extend(decision_curve_rows(cohort_name, y_eval, p_eval))
        calibration_payload[cohort_name] = (y_eval, p_eval)
        for j, cls in enumerate(CLASSES):
            binary = (y_eval == cls).astype(int)
            intercept, slope = calibration_stats(binary, p_eval[:, j])
            calibration_rows.append(
                {
                    "cohort": cohort_name,
                    "class": int(cls),
                    "n": len(y_eval),
                    "observed_prevalence": float(binary.mean()),
                    "mean_predicted_probability": float(p_eval[:, j].mean()),
                    "calibration_intercept": intercept,
                    "calibration_slope": slope,
                    "ece_10_equal_width_bins": ece_binary(binary, p_eval[:, j]),
                    "brier_binary": float(np.mean((binary - p_eval[:, j]) ** 2)),
                }
            )
    predictions = pd.concat(prediction_frames, ignore_index=True)
    predictions.to_csv(OUT / "all_cohort_baseline_predictions.csv", index=False)
    pd.DataFrame(metric_rows).to_csv(OUT / "overall_performance.csv", index=False)
    pd.DataFrame(ci_rows).to_csv(OUT / "overall_performance_bootstrap_ci.csv", index=False)
    pd.DataFrame(class_rows).to_csv(OUT / "class_specific_threshold_performance.csv", index=False)
    pd.DataFrame(calibration_rows).to_csv(OUT / "calibration_statistics.csv", index=False)
    pd.DataFrame(dca_rows).to_csv(OUT / "decision_curve_data.csv", index=False)
    pd.DataFrame(importance_rows).to_csv(OUT / "permutation_importance_by_fold.csv", index=False)
    importance = (
        pd.DataFrame(importance_rows)
        .groupby("feature", as_index=False)
        .agg(
            mean_auc_decrease=("auc_decrease_mean", "mean"),
            sd_between_folds=("auc_decrease_mean", "std"),
        )
        .sort_values("mean_auc_decrease", ascending=False)
    )
    importance.to_csv(OUT / "permutation_importance_summary.csv", index=False)
    metadata = {
        "random_state": RANDOM_STATE,
        "formal_label_files": {name: cfg["labels"].name for name, cfg in COHORTS.items()},
        "candidate_features": CANDIDATE_FEATURES,
        "fixed_predictor_panel": MODEL_FEATURES,
        "retained_features_missing_le_95pct_in_every_cohort": features,
        "excluded_features": excluded,
        "thresholds_selected_by_youden_on_MIMIC_OOF_only": thresholds,
        "training_n": int(len(y)),
        "training_class_counts": {str(k): int((y == k).sum()) for k in CLASSES},
        "cohort_total_n": {name: int(len(df)) for name, df in cohorts.items()},
        "cohort_observed_trajectory_n": {
            name: int(df["observed_class"].isin(CLASSES).sum()) for name, df in cohorts.items()
        },
        "model": "RandomForestClassifier with median+missing-indicator imputation and nested sigmoid calibration",
        "external_labels_used_for_fitting": False,
        "feature_availability_checked_in_all_cohorts": True,
    }
    (OUT / "model_metadata.json").write_text(json.dumps(metadata, indent=2), encoding="utf-8")
    print(json.dumps(metadata, indent=2), flush=True)


if __name__ == "__main__":
    main()
