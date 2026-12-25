from __future__ import annotations
__version__ = "2.1.1"
import math
from dataclasses import dataclass
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.compose import ColumnTransformer
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

RANDOM_STATE = 20260820
PROBABILITY_CLIP = (0.005, 0.995)
WEIGHT_TRIM = (0.05, 0.95)
HEMOSTATIC_COLUMNS = [
    "daily_hemo_ffp",
    "daily_hemo_plt",
    "daily_hemo_cryo",
    "daily_hemo_pcc",
    "daily_hemo_vitk",
    "daily_hemo_antifib",
    "daily_hemo_protamine",
    "daily_hemo_fibrinogen",
    "daily_hemo_prbc",
    "daily_hemo_rfviia",
]
BASELINE_HEMOSTATIC_COLUMNS = [
    "baseline_hemo_ffp",
    "baseline_hemo_plt",
    "baseline_hemo_cryo",
    "baseline_hemo_pcc",
    "baseline_hemo_vitk",
    "baseline_hemo_antifib",
    "baseline_hemo_protamine",
    "baseline_hemo_fibrinogen",
    "baseline_hemo_prbc",
    "baseline_hemo_rfviia",
]


@dataclass(frozen=True)
class AdjustmentScheme:
    name: str
    baseline: tuple[str, ...]
    time_varying: tuple[str, ...]
    common_across_cohorts: bool
    max_missing: float = 0.6


SCHEMES = (
    AdjustmentScheme(
        "parsimonious",
        (
            "anchor_age",
            "gender_num",
            "sofa_at_onset",
            "plt_min",
            "inr_max",
            "hgb_min",
            "vaso_use_baseline",
            "vent_use_baseline",
            "rrt_use_baseline",
        ),
        ("daily_plt_min", "daily_inr_max", "daily_vaso_use", "daily_vent_use", "daily_rrt_use"),
        True,
    ),
    AdjustmentScheme(
        "harmonized_primary",
        (
            "anchor_age",
            "gender_num",
            "sofa_at_onset",
            "hr_max",
            "map_min",
            "plt_min",
            "inr_max",
            "ptt_max",
            "hgb_min",
            "cr_max",
            "bun_max",
            "vaso_use_baseline",
            "vent_use_baseline",
            "rrt_use_baseline",
            "baseline_rescue_hemostasis",
        ),
        (
            "daily_plt_min",
            "daily_inr_max",
            "daily_ptt_max",
            "daily_cr_max",
            "daily_bili_max",
            "daily_vaso_use",
            "daily_vent_use",
            "daily_rrt_use",
            "daily_rescue_hemostasis",
        ),
        True,
    ),
    AdjustmentScheme(
        "extended_available",
        (
            "anchor_age",
            "gender_num",
            "sofa_at_onset",
            "charlson_comorbidity_index",
            "hr_max",
            "sbp_min",
            "map_min",
            "rr_max",
            "temp_max",
            "spo2_min",
            "plt_min",
            "inr_max",
            "pt_max",
            "ptt_max",
            "fibrinogen_min",
            "hgb_min",
            "wbc_max",
            "cr_max",
            "bun_max",
            "bicarb_min",
            "aniongap_max",
            "glucose_max",
            "bili_total_max",
            "albumin_min",
            "lac_max",
            "vaso_use_baseline",
            "vent_use_baseline",
            "rrt_use_baseline",
            "positive_culture_baseline",
            "baseline_rescue_hemostasis",
            "hosp_heparin_rate",
        ),
        (
            "daily_plt_min",
            "daily_inr_max",
            "daily_ptt_max",
            "daily_fibrinogen_min",
            "daily_d_dimer_max",
            "daily_cr_max",
            "daily_bili_max",
            "daily_lac_max",
            "daily_pf_ratio",
            "daily_vaso_use",
            "daily_vent_use",
            "daily_rrt_use",
            "daily_rescue_hemostasis",
        ),
        False,
    ),
)


def read_csv(path: Path) -> pd.DataFrame:
    for encoding in ("utf-8-sig", "gbk", "utf-8"):
        try:
            return pd.read_csv(path, encoding=encoding, low_memory=False)
        except UnicodeDecodeError:
            pass
    raise UnicodeError(f"Unable to decode {path}")


def normalize_id(series: pd.Series) -> pd.Series:
    return series.astype("string").str.strip().str.replace("\\.0$", "", regex=True)


def numeric(series: pd.Series) -> pd.Series:
    return pd.to_numeric(series, errors="coerce")


def make_binary_composite(frame: pd.DataFrame, columns: list[str]) -> pd.Series:
    existing = [col for col in columns if col in frame]
    if not existing:
        return pd.Series(0.0, index=frame.index)
    values = frame[existing].apply(pd.to_numeric, errors="coerce").fillna(0)
    return (values.max(axis=1) > 0).astype(float)


def load_cohort(
    name: str, cfg: dict[str, Path], predictions: pd.DataFrame
) -> tuple[pd.DataFrame, pd.DataFrame]:
    wide = read_csv(cfg["wide"]).copy()
    long = read_csv(cfg["long"]).copy()
    wide["stay_key"] = normalize_id(wide["stay_id"])
    long["stay_key"] = normalize_id(long["stay_id"])
    long["day_index"] = numeric(long["day_index"])
    long = long[long["day_index"].between(0, 27)].drop_duplicates(["stay_key", "day_index"]).copy()
    long["day_index"] = long["day_index"].astype(int)
    long["daily_heparin_use"] = numeric(long["daily_heparin_use"]).fillna(0).gt(0).astype(int)
    pred = predictions[predictions["cohort"] == name].copy()
    pred["stay_key"] = normalize_id(pred["stay_id"])
    wide = wide.merge(
        pred[["stay_key", "predicted_class", "prob_class_1", "prob_class_2", "prob_class_3"]],
        on="stay_key",
        how="left",
        validate="one_to_one",
    )
    wide["predicted_class"] = numeric(wide["predicted_class"])
    wide["gender_num"] = (
        wide["gender"]
        .astype("string")
        .str.upper()
        .map({"M": 1.0, "MALE": 1.0, "1": 1.0, "F": 0.0, "FEMALE": 0.0, "0": 0.0})
        .fillna(numeric(wide["gender"]))
    )
    wide["baseline_rescue_hemostasis"] = make_binary_composite(wide, BASELINE_HEMOSTATIC_COLUMNS)
    long["daily_rescue_hemostasis"] = make_binary_composite(long, HEMOSTATIC_COLUMNS)
    first_start = (
        long[long["daily_heparin_use"] == 1]
        .groupby("stay_key")["day_index"]
        .min()
        .rename("init_day")
    )
    wide = wide.merge(first_start, on="stay_key", how="left")
    wide["init_day"] = numeric(wide["init_day"])
    baseline_columns = sorted({col for scheme in SCHEMES for col in scheme.baseline})
    merge_columns = [
        "stay_key",
        "predicted_class",
        "init_day",
        "days_to_death",
        "days_to_discharge",
        "days_to_bleeding",
        "outcome_mort_28d",
        "outcome_bleeding_event",
    ]
    merge_columns += [col for col in baseline_columns if col in wide and col not in merge_columns]
    long = long.merge(
        wide[merge_columns],
        on="stay_key",
        how="inner",
        validate="many_to_one",
        suffixes=("", "_wide"),
    )
    for col in (
        "predicted_class",
        "init_day",
        "days_to_death",
        "days_to_discharge",
        "days_to_bleeding",
        "outcome_mort_28d",
        "outcome_bleeding_event",
    ):
        wide_name = f"{col}_wide"
        if wide_name in long:
            if col in long:
                long[col] = numeric(long[wide_name]).combine_first(numeric(long[col]))
            else:
                long[col] = numeric(long[wide_name])
            long.drop(columns=[wide_name], inplace=True)
    for col in baseline_columns:
        wide_name = f"{col}_wide"
        if wide_name in long:
            long[col] = (
                numeric(long[wide_name]).combine_first(numeric(long[col]))
                if col in long
                else numeric(long[wide_name])
            )
            long.drop(columns=[wide_name], inplace=True)
        elif col in long:
            long[col] = numeric(long[col])
    long = long.sort_values(["stay_key", "day_index"]).reset_index(drop=True)
    long["previously_started"] = (
        long.groupby("stay_key")["daily_heparin_use"].cummax().shift(fill_value=0)
    )
    first_rows = long.groupby("stay_key").cumcount().eq(0)
    long.loc[first_rows, "previously_started"] = 0
    long["init_today"] = (
        (long["daily_heparin_use"] == 1) & (long["previously_started"] == 0)
    ).astype(int)
    long["at_risk_for_initiation"] = (long["previously_started"] == 0).astype(int)
    return (wide, long)


def select_features(
    frame: pd.DataFrame, candidates: tuple[str, ...], max_missing: float
) -> list[str]:
    selected = []
    for col in candidates:
        if col not in frame:
            continue
        values = numeric(frame[col])
        if values.isna().mean() > max_missing or values.nunique(dropna=True) < 2:
            continue
        selected.append(col)
    return selected


def add_lagged_history(
    long: pd.DataFrame, candidates: tuple[str, ...], max_missing: float
) -> tuple[pd.DataFrame, list[str]]:
    data = long.copy()
    available = select_features(data, candidates, max_missing)
    lagged = []
    for col in available:
        lag = f"lag1_{col}"
        data[lag] = data.groupby("stay_key", sort=False)[col].shift(1)
        lagged.append(lag)
    return (data, lagged)


def probability_model(features: list[str]) -> Pipeline:
    transform = ColumnTransformer(
        [
            (
                "numeric",
                Pipeline(
                    [
                        ("impute", SimpleImputer(strategy="median", add_indicator=True)),
                        ("scale", StandardScaler()),
                    ]
                ),
                features,
            )
        ],
        remainder="drop",
    )
    return Pipeline(
        [
            ("transform", transform),
            (
                "model",
                LogisticRegression(
                    penalty="l2",
                    C=10.0,
                    solver="lbfgs",
                    max_iter=3000,
                    random_state=RANDOM_STATE,
                ),
            ),
        ]
    )


def trim_weights(clones: pd.DataFrame, lower: float, upper: float) -> tuple[pd.DataFrame, dict]:
    data = clones.copy()
    bounds = {}
    data["weight"] = data["raw_weight"]
    for strategy in (0, 1):
        mask = data["strategy"] == strategy
        lo, hi = data.loc[mask, "raw_weight"].quantile([lower, upper])
        data.loc[mask, "weight"] = data.loc[mask, "raw_weight"].clip(lo, hi)
        bounds[str(strategy)] = {"lower": float(lo), "upper": float(hi)}
    return (data, bounds)


def cloglog_loglik_score_info(
    beta: np.ndarray, design: np.ndarray, outcome: np.ndarray, weights: np.ndarray
) -> tuple[float, np.ndarray, np.ndarray, np.ndarray]:
    eta = np.clip(design @ beta, -20.0, 5.0)
    rate = np.exp(eta)
    event_log_probability = np.log(-np.expm1(-rate))
    loglikelihood = float(
        np.sum(weights * (outcome * event_log_probability - (1 - outcome) * rate))
    )
    event_score = np.zeros_like(rate)
    moderate = rate < 50
    event_score[moderate] = rate[moderate] / np.expm1(rate[moderate])
    score_scalar = np.where(outcome == 1, event_score, -rate)
    gradient = design.T @ (weights * score_scalar)
    event_information = np.zeros_like(rate)
    r = rate[moderate]
    exp_r = np.exp(r)
    denominator = np.expm1(r) ** 2
    event_information[moderate] = r * (r * exp_r - exp_r + 1) / denominator
    information_scalar = np.where(outcome == 1, event_information, rate)
    information = design.T @ ((weights * information_scalar)[:, None] * design)
    return (loglikelihood, gradient, information, score_scalar)


def fit_weighted_cloglog(
    design: pd.DataFrame, outcome: pd.Series, weights: pd.Series, clusters: pd.Series
) -> tuple[np.ndarray, np.ndarray]:
    x = design.to_numpy(float)
    y = outcome.to_numpy(float)
    w = weights.to_numpy(float)
    beta = np.zeros(x.shape[1], dtype=float)
    event_rate = np.clip(np.average(y, weights=w), 1e-06, 1 - 1e-06)
    beta[0] = math.log(-math.log(1 - event_rate))
    ridge = np.eye(x.shape[1]) * 1e-07
    previous = -np.inf
    for _ in range(100):
        loglikelihood, gradient, information, _ = cloglog_loglik_score_info(beta, x, y, w)
        try:
            step = np.linalg.solve(information + ridge, gradient)
        except np.linalg.LinAlgError:
            step = np.linalg.pinv(information + ridge) @ gradient
        multiplier = 1.0
        candidate = beta + step
        candidate_loglikelihood, _, _, _ = cloglog_loglik_score_info(candidate, x, y, w)
        while candidate_loglikelihood < loglikelihood and multiplier > 1e-05:
            multiplier *= 0.5
            candidate = beta + multiplier * step
            candidate_loglikelihood, _, _, _ = cloglog_loglik_score_info(candidate, x, y, w)
        beta = candidate
        if (
            np.max(np.abs(multiplier * step)) < 1e-08
            or abs(candidate_loglikelihood - previous) < 1e-08
        ):
            break
        previous = candidate_loglikelihood
    _, _, information, score_scalar = cloglog_loglik_score_info(beta, x, y, w)
    bread = np.linalg.pinv(information + ridge)
    row_scores = x * (w * score_scalar)[:, None]
    score_frame = pd.DataFrame(row_scores)
    score_frame["cluster"] = clusters.astype(str).to_numpy()
    cluster_scores = score_frame.groupby("cluster", sort=False).sum(numeric_only=True).to_numpy()
    meat = cluster_scores.T @ cluster_scores
    covariance = bread @ meat @ bread
    n_clusters = len(cluster_scores)
    n_rows = len(x)
    n_parameters = x.shape[1]
    if n_clusters > 1 and n_rows > n_parameters:
        covariance *= n_clusters / (n_clusters - 1) * ((n_rows - 1) / (n_rows - n_parameters))
    return (beta, covariance)


def event_screen(clones: pd.DataFrame) -> str:
    e = clones.loc[clones.event.eq(1), ["stay_key", "strategy", "day_index"]]
    if e.duplicated(["stay_key", "strategy"]).any():
        raise ValueError("More than one event in a retained clone")
    n = e.stay_key.nunique()
    if n < 10:
        return "Fewer than 10 distinct admissions with a retained event"
    if e.strategy.value_counts().reindex([0, 1], fill_value=0).min() < 3:
        return "Fewer than three events in one strategy"
    if len(e) == 2 * n:
        return "All events shared between strategies"
    day = clones.day_index.to_numpy(dtype=int)
    arm = clones.strategy.to_numpy(dtype=int)
    cells = 2 * day + arm
    events = np.bincount(cells[clones.event.to_numpy() == 1], minlength=56)
    total = np.bincount(cells, minlength=56)
    i = np.arange(len(total))
    t = (i // 2) / 27.0
    x = np.column_stack([np.ones(len(i)), i % 2, t, t**2, t**3])
    mixed = (events > 0) & (total > events)
    if np.linalg.matrix_rank(x[mixed], tol=1e-10) < 5:
        from scipy.optimize import linprog
        if np.linalg.matrix_rank(x[total > 0], tol=1e-10) < 5:
            return "Rank-deficient outcome model"
        a = np.vstack((x[events > 0], -x[total > events]))
        test = linprog(-a.sum(axis=0), A_ub=-a, b_ub=np.zeros(len(a)),
                       bounds=(-1, 1), method="highs")
        if not test.success or test.fun < -1e-8:
            return "Separation or indeterminate outcome model"
    return ""


def fit_effect(clones: pd.DataFrame) -> dict:
    reason = event_screen(clones)
    if reason:
        return {
            "hr": math.nan,
            "ci_low": math.nan,
            "ci_high": math.nan,
            "p": math.nan,
            "events": int(clones.event.sum()),
            "person_days": int(len(clones)),
            "n_stays": int(clones["stay_key"].nunique()),
            "not_estimable_reason": reason,
        }
    time = clones["day_index"] / 27.0
    design = pd.DataFrame(
        {
            "intercept": 1.0,
            "strategy": clones["strategy"].astype(float),
            "time": time,
            "time2": time**2,
            "time3": time**3,
        },
        index=clones.index,
    )
    coefficients, covariance = fit_weighted_cloglog(
        design, clones["event"], clones["weight"], clones["stay_key"]
    )
    index = design.columns.get_loc("strategy")
    beta = float(coefficients[index])
    se = float(math.sqrt(max(covariance[index, index], 0)))
    return {
        "hr": float(np.exp(beta)),
        "ci_low": float(np.exp(beta - 1.96 * se)),
        "ci_high": float(np.exp(beta + 1.96 * se)),
        "p": float(2 * stats.norm.sf(abs(beta / se))),
        "events": int(clones["event"].sum()),
        "person_days": int(len(clones)),
        "n_stays": int(clones["stay_key"].nunique()),
    }


def weighted_stats(values: pd.Series, weights: pd.Series) -> tuple[float, float]:
    valid = values.notna() & weights.notna() & (weights > 0)
    if not valid.any():
        return (math.nan, math.nan)
    x = values.loc[valid].to_numpy(float)
    w = weights.loc[valid].to_numpy(float)
    mean = float(np.average(x, weights=w))
    variance = float(np.average((x - mean) ** 2, weights=w))
    return (mean, variance)
