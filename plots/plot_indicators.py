from pathlib import Path

__version__ = "2.1.0"

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns
from scipy import stats
import sys

DATA, LABELS, OUTPUT = map(Path, sys.argv[1:])
INPUT = DATA / "mimic_patient_level_all.csv"
VARIABLES = [
    ("sofa_at_onset", "mSOFA at T0"),
    ("inr_max", "Maximum INR"),
    ("pt_max", "Maximum PT (s)"),
    ("ptt_max", "Maximum APTT (s)"),
    ("plt_min", "Minimum PLT (×10⁹/L)"),
    ("cr_max", "Maximum creatinine (mg/dL)"),
]
COLORS = {1: "#1aa64a", 2: "#7099df", 3: "#e6837d"}


def main() -> None:
    OUTPUT.mkdir(parents=True, exist_ok=True)
    frame = pd.read_csv(INPUT, usecols=["stay_id"] + [key for key, label in VARIABLES])
    lab = pd.read_csv(
        LABELS / "mimic_SIC_Phenotypes_k3_3dots96h_all.csv",
        usecols=["stay_id", "Final_Clinical_Class"],
    )
    frame = frame.merge(lab, on="stay_id", validate="one_to_one").rename(
        columns={"Final_Clinical_Class": "pattern"}
    )
    frame = frame[frame["pattern"].isin((1, 2, 3))].copy()
    frame["pattern"] = frame["pattern"].astype(int)
    sns.set_theme(style="whitegrid", context="talk")
    plt.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 16,
            "axes.titlesize": 18,
            "axes.labelsize": 17,
            "xtick.labelsize": 15,
            "ytick.labelsize": 15,
        }
    )
    figure, axes = plt.subplots(2, 3, figsize=(18, 11), constrained_layout=True)
    for panel, (variable, label) in zip(axes.flat, VARIABLES):
        values = frame[["pattern", variable]].dropna()
        groups = [values.loc[values["pattern"].eq(pattern), variable] for pattern in (1, 2, 3)]
        p_value = stats.kruskal(*groups).pvalue
        sns.boxplot(
            data=values,
            x="pattern",
            y=variable,
            hue="pattern",
            palette=COLORS,
            legend=False,
            showfliers=False,
            width=0.72,
            linewidth=1.3,
            ax=panel,
        )
        panel.set_title(
            "Kruskal–Wallis P < 0.001" if p_value < 0.001 else f"Kruskal–Wallis P = {p_value:.3f}",
            fontweight="bold",
        )
        panel.set_xlabel("Observed trajectory pattern")
        panel.set_ylabel(label)
        panel.set_xticks((0, 1, 2), labels=("1", "2", "3"))
    figure.savefig(
        OUTPUT / "Figure_S10_revised.tif",
        dpi=300,
        bbox_inches="tight",
        pil_kwargs={"compression": "tiff_lzw"},
    )
    plt.close(figure)


if __name__ == "__main__":
    main()
