from pathlib import Path

__version__ = "2.1.0"

import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.calibration import calibration_curve

src, OUT = map(Path, sys.argv[1:])
OUT.mkdir(exist_ok=True, parents=True)
pred = pd.read_csv(src / "all_cohort_baseline_predictions.csv")
COHORTS = ("MIMIC-IV", "eICU")
CLASSES = (1, 2, 3)
calibration_payload = {}
for cohort in COHORTS:
    frame = pred[pred.cohort.eq(cohort) & pred.observed_class.isin(CLASSES)]
    y = frame.observed_class.to_numpy(dtype=int)
    scores = frame[[f"prob_class_{k}" for k in CLASSES]].to_numpy()
    if len(y) == 0 or not np.allclose(scores.sum(axis=1), 1.0):
        raise ValueError(f"Invalid prediction table for {cohort}")
    calibration_payload[cohort] = (y, scores)

fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.2), sharex=True, sharey=True)
colors = {"MIMIC-IV": "#2F6B9A", "eICU": "#D57A1F"}
for ax, cls in zip(axes, CLASSES):
    for cohort_name, (y_eval, p_eval) in calibration_payload.items():
        binary = (y_eval == cls).astype(int)
        observed, predicted = calibration_curve(
            binary, p_eval[:, cls - 1], n_bins=10, strategy="quantile"
        )
        ax.plot(
            predicted,
            observed,
            marker="o",
            lw=1.5,
            ms=3.5,
            label=cohort_name,
            color=colors[cohort_name],
        )
    ax.plot([0, 1], [0, 1], "--", color="0.45", lw=1)
    ax.set_title(f"Pattern {cls}")
    ax.set_xlabel("Predicted probability")
    ax.grid(alpha=0.2)
axes[0].set_ylabel("Observed proportion")
axes[-1].legend(frameon=False)
fig.tight_layout()
fig.savefig(OUT / "Figure_S11_revised.tif", dpi=300, pil_kwargs={"compression": "tiff_lzw"})
plt.close(fig)
dca = pd.read_csv(src / "decision_curve_data.csv")
fig, axes = plt.subplots(len(COHORTS), len(CLASSES), figsize=(14.5, 4 * len(COHORTS)), sharex=True)
for row_idx, cohort_name in enumerate(COHORTS):
    for col_idx, cls in enumerate(CLASSES):
        ax = axes[row_idx, col_idx]
        part = dca[(dca.cohort == cohort_name) & (dca["class"] == cls)]
        ax.plot(part.threshold, part.model_net_benefit, color="#2F6B9A", label="Model")
        ax.plot(
            part.threshold,
            part.treat_all_net_benefit,
            color="#D57A1F",
            ls="--",
            label="Assign all",
        )
        ax.axhline(0, color="0.4", ls=":", label="Assign none")
        ax.set_title(f"{cohort_name}, Pattern {cls}", fontsize=12)
        ax.set_ylim(bottom=0)
        ax.tick_params(axis="both", labelsize=10)
        ax.grid(alpha=0.15)
        if row_idx == len(COHORTS) - 1:
            ax.set_xlabel("Threshold probability", fontsize=11)
        if col_idx == 0:
            ax.set_ylabel("Net benefit", fontsize=11)
axes[0, 2].legend(frameon=False, fontsize=10)
fig.tight_layout()
fig.savefig(OUT / "Figure_S12_revised.tif", dpi=300, pil_kwargs={"compression": "tiff_lzw"})
plt.close(fig)
