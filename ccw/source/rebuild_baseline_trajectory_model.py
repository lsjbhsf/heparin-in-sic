from __future__ import annotations
__version__ = "2.1.0"
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.calibration import CalibratedClassifierCV, calibration_curve
from sklearn.compose import ColumnTransformer
from sklearn.ensemble import RandomForestClassifier
from sklearn.impute import SimpleImputer
from sklearn.pipeline import Pipeline

TARGET = Path(".")
SOURCE = Path(".")
RANDOM_STATE = 20260819
CLASSES = np.array([1, 2, 3], dtype=int)
CANDIDATE_FEATURES = [
    "plt_min",
    "pt_max",
    "inr_max",
    "ptt_max",
    "anchor_age",
    "bun_max",
    "wbc_max",
    "glucose_max",
    "hr_max",
    "hgb_min",
    "cr_max",
    "sbp_min",
    "map_min",
    "sofa_at_onset",
    "rr_max",
    "spo2_min",
    "vent_use_baseline",
    "gender",
    "vaso_use_baseline",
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
                    n_jobs=-1,
                ),
            ),
        ]
    )
    return CalibratedClassifierCV(estimator=base, method="sigmoid", cv=3, n_jobs=-1)


def align_proba(model: CalibratedClassifierCV, x: pd.DataFrame) -> np.ndarray:
    raw = model.predict_proba(x)
    out = np.zeros((len(x), len(CLASSES)), dtype=float)
    for idx, cls in enumerate(model.classes_):
        out[:, np.where(CLASSES == int(cls))[0][0]] = raw[:, idx]
    return out
