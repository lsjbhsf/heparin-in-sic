from pathlib import Path

__version__ = "2.1.0"

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from sklearn.metrics import auc, confusion_matrix, roc_curve
import sys

src, OUTPUT = map(Path, sys.argv[1:])
PREDICTIONS = src / "all_cohort_baseline_predictions.csv"
IMPORTANCE = src / "permutation_importance_summary.csv"
OUTPUT.mkdir(parents=True, exist_ok=True)
predictions = pd.read_csv(PREDICTIONS)
importance = pd.read_csv(IMPORTANCE).head(15).sort_values("mean_auc_decrease")
cohorts = ["MIMIC-IV", "eICU"]
colors = {1: "#2c7bb6", 2: "#d7191c", 3: "#1a9641"}
sns.set_theme(style="whitegrid", context="talk")
plt.rcParams.update(
    {"font.size": 14, "axes.titlesize": 16, "axes.labelsize": 15, "legend.fontsize": 12}
)
figure = plt.figure(figsize=(13.5, 19))
grid = figure.add_gridspec(3, len(cohorts), height_ratios=[1.0, 1.0, 0.85], hspace=0.35, wspace=0.25)
panel = 0
for column, cohort in enumerate(cohorts):
    frame = (
        predictions.loc[predictions["cohort"].eq(cohort)].dropna(subset=["observed_class"]).copy()
    )
    frame["observed_class"] = frame["observed_class"].astype(int)
    ax = figure.add_subplot(grid[0, column])
    class_aucs = []
    for class_id in [1, 2, 3]:
        truth = frame["observed_class"].eq(class_id).astype(int)
        score = frame[f"prob_class_{class_id}"]
        false_positive, true_positive, _ = roc_curve(truth, score)
        class_auc = auc(false_positive, true_positive)
        class_aucs.append(class_auc)
        ax.plot(
            false_positive,
            true_positive,
            color=colors[class_id],
            linewidth=2.3,
            label=f"Pattern {class_id}: {class_auc:.3f}",
        )
    ax.plot([0, 1], [0, 1], linestyle="--", color="gray", linewidth=1.5)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_xlabel("False-positive rate")
    ax.set_ylabel("True-positive rate" if column == 0 else "")
    ax.set_title(f"{cohort}: one-vs-rest ROC\nMacro AUC {np.mean(class_aucs):.3f}")
    ax.legend(loc="lower right", fontsize=10)
    ax.text(
        -0.14, 1.08, chr(ord("A") + panel), transform=ax.transAxes, fontsize=24, fontweight="bold"
    )
    panel += 1
    ax = figure.add_subplot(grid[1, column])
    matrix = confusion_matrix(frame["observed_class"], frame["predicted_class"], labels=[1, 2, 3])
    normalized = matrix / matrix.sum(axis=1, keepdims=True)
    labels = np.empty_like(matrix, dtype=object)
    for row in range(3):
        for col in range(3):
            labels[row, col] = f"{matrix[row, col]:,}\n{normalized[row, col]:.1%}"
    sns.heatmap(
        normalized, annot=labels, fmt="", cmap="Blues", vmin=0, vmax=1, cbar=column == len(cohorts) - 1, ax=ax
    )
    ax.set_xlabel("Predicted pattern")
    ax.set_ylabel("Observed pattern" if column == 0 else "")
    ax.set_title(f"{cohort}: confusion matrix")
    ax.set_xticklabels([1, 2, 3])
    ax.set_yticklabels([1, 2, 3], rotation=0)
    ax.text(
        -0.14, 1.08, chr(ord("A") + panel), transform=ax.transAxes, fontsize=24, fontweight="bold"
    )
    panel += 1
ax = figure.add_subplot(grid[2, :])
feature_labels = importance["feature"].replace(
    {
        "plt_min": "PLT minimum",
        "pt_max": "PT maximum",
        "bun_max": "BUN maximum",
        "inr_max": "INR maximum",
        "sofa_at_onset": "mSOFA at T0",
        "anchor_age": "Age",
        "ptt_max": "APTT maximum",
        "cr_max": "Creatinine maximum",
        "glucose_max": "Glucose maximum",
        "wbc_max": "WBC maximum",
        "hr_max": "Heart rate maximum",
        "rr_max": "Respiratory rate maximum",
        "vent_use_baseline": "Mechanical ventilation at T0",
        "spo2_min": "SpO2 minimum",
        "sbp_min": "Systolic BP minimum",
    }
)
ax.barh(
    feature_labels,
    importance["mean_auc_decrease"],
    xerr=importance["sd_between_folds"],
    color="#4c78a8",
    alpha=0.9,
)
ax.axvline(0, color="black", linewidth=1)
ax.set_xlabel("Decrease in cross-validated macro AUC after permutation")
ax.set_title("MIMIC-IV derivation cohort: permutation importance")
ax.text(-0.06, 1.08, chr(ord("A") + panel), transform=ax.transAxes, fontsize=24, fontweight="bold")
figure.savefig(
    OUTPUT / "Figure_S9_revised.tif",
    dpi=300,
    bbox_inches="tight",
    pil_kwargs={"compression": "tiff_lzw"},
)
plt.close(figure)
