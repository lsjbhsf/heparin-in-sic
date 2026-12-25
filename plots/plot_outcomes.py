from pathlib import Path

__version__ = "2.1.0"

import argparse
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec

COHORTS = ("MIMIC-IV", "eICU")
COLORS = {1: "#f00000", 0: "#004d8d"}
LABELS = {1: "Early use", 0: "Sustained nonuse"}
RISK_DAYS = (0, 5, 10, 15, 20, 25)
plt.rcParams.update(
    {
        "font.family": "Arial",
        "font.size": 11,
        "font.weight": "normal",
        "axes.labelsize": 12,
        "axes.labelweight": "bold",
        "axes.titlesize": 13,
        "axes.titleweight": "bold",
        "xtick.labelsize": 10.5,
        "ytick.labelsize": 10.5,
        "legend.fontsize": 10.5,
        "axes.linewidth": 1.7,
    }
)


def format_p(value: float) -> str:
    if not np.isfinite(value):
        return "NE"
    if value < 0.001:
        return "<0.001"
    return f"{value:.3f}"


def style_axis(ax: plt.Axes, metric: str, cohort_title: str | None = None) -> None:
    ax.set_xlim(0, 28)
    ax.set_xticks(RISK_DAYS)
    ax.set_xlabel("Days of Follow-up")
    if metric == "survival":
        ax.set_ylim(0, 1.02)
        ax.set_ylabel("1 − Cumulative Incidence\nof In-Hospital Death")
    else:
        ax.set_ylim(0, 1.02)
        ax.set_ylabel("Cumulative Incidence (Bleeding)")
    ax.set_xlabel("Days of Follow-up", labelpad=13)
    ax.tick_params(axis="x", pad=5)
    if cohort_title:
        ax.set_title(cohort_title, pad=5)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(width=1.7, length=5)
    for tick in ax.get_xticklabels() + ax.get_yticklabels():
        tick.set_fontweight("bold")


def draw_risk_table(ax: plt.Axes, table) -> None:
    ax.set_axis_off()
    column_x = np.linspace(0.2, 0.97, len(RISK_DAYS))
    row_positions = {
        (1, "group"): 0.76,
        (1, "at_risk"): 0.61,
        (1, "censored"): 0.46,
        (1, "events"): 0.31,
        (0, "group"): 0.1,
        (0, "at_risk"): -0.05,
        (0, "censored"): -0.2,
        (0, "events"): -0.35,
    }
    ax.text(0.13, 0.90, "Day", ha="right", va="center", fontsize=9.2, fontweight="bold")
    for x, d in zip(column_x, RISK_DAYS):
        ax.text(x, 0.90, str(d), ha="center", va="center", fontsize=9.2, fontweight="bold")
    for strategy, name in LABELS.items():
        ax.text(
            0.13,
            row_positions[strategy, "group"],
            name,
            ha="right",
            va="center",
            fontsize=10.0,
            fontweight="bold",
        )
        for metric, label in (
            ("at_risk", "At risk"),
            ("censored", "Other exits"),
            ("events", "Events"),
        ):
            y = row_positions[strategy, metric]
            ax.text(0.13, y, label, ha="right", va="center", fontsize=9.2, fontweight="bold")
            part = table[table["strategy"] == strategy].set_index("day")
            for x, day in zip(column_x, RISK_DAYS):
                ax.text(
                    x,
                    y,
                    f"{int(part.loc[day, metric]):,}",
                    ha="center",
                    va="center",
                    fontsize=9.2,
                    fontweight="bold",
                )


def save_figure(fig: plt.Figure, stem: str) -> None:
    fig.savefig(
        OUT / f"{stem}_revised.tif",
        dpi=300,
        bbox_inches="tight",
        bbox_extra_artists=[a.xaxis.label for a in fig.axes] if stem == "Figure_S1" else None,
        facecolor="white",
        pil_kwargs={"compression": "tiff_lzw"},
    )
    plt.close(fig)


FEATURE_LABELS = {
    "anchor_age": "Age",
    "gender_num": "Sex",
    "sofa_at_onset": "mSOFA at T0",
    "hr_max": "Maximum heart rate",
    "map_min": "Minimum mean arterial pressure",
    "plt_min": "Minimum PLT",
    "inr_max": "Maximum INR",
    "ptt_max": "Maximum APTT",
    "hgb_min": "Minimum hemoglobin",
    "cr_max": "Maximum creatinine",
    "bun_max": "Maximum blood urea nitrogen",
    "vaso_use_baseline": "Vasoactive support at T0",
    "vent_use_baseline": "Mechanical ventilation at T0",
    "rrt_use_baseline": "Renal replacement therapy at T0",
    "baseline_rescue_hemostasis": "Rescue hemostasis at T0",
}


def love_plot() -> None:
    balance = pd.read_csv(BALANCE)
    data = balance[
        balance.cohort.isin(COHORTS) & (balance.day == 5)
        & (balance.outcome == "mortality") & (balance.trim == 0.05)
    ].copy()
    data["feature"] = data.variable
    data["abs_smd_weighted"] = data.smd.abs()
    data["abs_smd_unweighted"] = data.unweighted_smd.abs()
    fig, axes = plt.subplots(1, len(COHORTS), figsize=(6.25 * len(COHORTS), 8.4), sharex=True)
    for ax, letter, cohort in zip(axes, ("A", "B"), COHORTS):
        part = data[data["cohort"].eq(cohort)].sort_values("abs_smd_unweighted")
        if len(part) != len(FEATURE_LABELS) or set(part.variable) != set(FEATURE_LABELS):
            raise ValueError(f"{cohort}: missing or duplicate balance terms")
        y = np.arange(len(part))
        ax.hlines(
            y, part["abs_smd_weighted"], part["abs_smd_unweighted"], color="#aaaaaa", linewidth=2.2
        )
        ax.scatter(
            part["abs_smd_unweighted"], y, s=95, color="#d97706", label="Unweighted", zorder=3
        )
        ax.scatter(
            part["abs_smd_weighted"], y, s=95, color="#07559a", label="Weighted", zorder=3
        )
        ax.axvline(0.1, color="#a11b1b", linestyle="--", linewidth=2.5)
        ax.set_yticks(y)
        ax.set_yticklabels(
            part["feature"].replace(FEATURE_LABELS), fontsize=12.5, fontweight="bold"
        )
        ax.set_title(f"{letter}     {cohort}", loc="left", fontsize=18, fontweight="bold")
        ax.set_xlabel("Absolute standardized mean difference", fontsize=14, fontweight="bold")
        ax.grid(axis="x", alpha=0.2, linewidth=1.0)
        ax.tick_params(axis="x", labelsize=13, width=2)
        for tick in ax.get_xticklabels():
            tick.set_fontweight("bold")
    axes[0].legend(frameon=False, loc="lower right", prop={"size": 13, "weight": "bold"})
    fig.tight_layout()
    save_figure(fig, "Figure_S1")


def panel(fig, spec, curve, effect, letter, mort, title, g):
    ax = fig.add_subplot(spec[0])
    tbl = fig.add_subplot(spec[1])
    rows = []
    for arm in (1, 0):
        a = curve[curve.arm.eq(arm)].sort_values("day").copy()
        for col in ["events", "competing"]:
            expected = a[col].cumsum() - a[col]
            if f"{col}_before" in a and a[f"{col}_before"].notna().any():
                np.testing.assert_allclose(a[f"{col}_before"], expected)
            a[f"{col}_before"] = expected
        for side, factor in [("low", -1.96), ("high", 1.96)]:
            expected = (a.risk + factor * a.se).clip(0, 1)
            if f"risk_{side}" in a and a[f"risk_{side}"].notna().any():
                np.testing.assert_allclose(a[f"risk_{side}"], expected, atol=1e-12)
            a[f"risk_{side}"] = expected
        assert np.array_equal(a.day, np.arange(28))
        x = np.arange(29)
        f = np.r_[0, a.risk.to_numpy()]
        assert np.min(np.diff(f)) >= -1e-10
        y = 1 - f if mort else f
        ax.step(x, y, where="post", color=COLORS[arm], linewidth=3.0, label=LABELS[arm], zorder=3)
        if mort:
            lo = 1 - np.r_[0, a.risk_high.to_numpy()]
            hi = 1 - np.r_[0, a.risk_low.to_numpy()]
            assert np.all(lo <= y + 1e-9) and np.all(y <= hi + 1e-9)
            ax.fill_between(
                x, lo, hi, step="post", color=COLORS[arm], alpha=0.13, linewidth=0, zorder=1
            )
        other = effect.n - a.at_risk - a.events_before
        assert (other >= a.competing_before).all() and other.is_monotonic_increasing
        rows.append(a.assign(strategy=arm, censored=other, events=a.events_before))
    style_axis(ax, "survival" if mort else "cumulative_incidence", title)
    ax.legend(
        loc="lower right" if mort else "upper right",
        frameon=False,
        prop={"size": 10.5, "weight": "normal"},
    )
    p = format_p(effect.p)
    p_note = "P < 0.001" if p == "<0.001" else f"P = {p}"
    label = f"Hazard Ratio: {effect.hr:.3f} (95% CI: {effect.ci_low:.3f}-{effect.ci_high:.3f})\n{p_note}"
    ax.text(
        0.05,
        0.22 if mort or g == 5 else 0.50,
        label,
        transform=ax.transAxes,
        fontsize=10,
        fontweight="bold",
        va="bottom",
    )
    ax.text(
        -0.25, 1.08, letter, transform=ax.transAxes, fontsize=15, fontweight="bold", va="bottom"
    )
    if not mort:
        ax.xaxis.labelpad = 9
    draw_risk_table(tbl, pd.concat(rows))


def main(src):
    curves = pd.read_csv(src / "curves.csv")
    effects = pd.read_csv(src / "effects.csv")
    love_plot()
    for name, g, groups in [
        ("2", 5, [0]),
        ("4", 5, [2]),
        ("5", 5, [0, 2]),
        ("S2", 2, [0]),
        ("S3", 2, [2]),
        ("S4", 3, [0]),
        ("S5", 3, [2]),
        ("S6", 4, [0]),
        ("S7", 4, [2]),
        ("S8", 4, [0, 2]),
    ]:
        mort = len(groups) == 1
        endpoint = "mortality" if mort else "bleeding"
        fig = plt.figure(figsize=(6 * len(COHORTS), 6.5 if mort else 13.2), facecolor="white")
        outer = GridSpec(len(groups), len(COHORTS), figure=fig, wspace=0.33, hspace=0.42)
        for row, k in enumerate(groups):
            for col, cohort in enumerate(COHORTS):

                def select(v):
                    return v[
                        (v.outcome == endpoint)
                        & (v.cohort == cohort)
                        & (v.pattern == k)
                        & (v.scheme == "harmonized_primary")
                        & (v.family == "core")
                        & (v.restriction == "all")
                        & (v.grace == g)
                        & (v.trim == (0.05 if g == 5 else 0.01))
                    ]

                a = select(curves[curves.weighted])
                e = select(effects)
                if len(a) != 56 or len(e) != 1:
                    raise ValueError(f"{name}, {cohort}, pattern {k}: missing or duplicate results")
                if not np.all(a.groupby("arm").day.nunique().to_numpy() == 28):
                    raise ValueError("Incomplete follow-up grid")
                inner = GridSpecFromSubplotSpec(
                    2, 1, subplot_spec=outer[row, col], height_ratios=(3.4, 2.4), hspace=0.34
                )
                title = (
                    None if mort else cohort + (" overall" if k == 0 else " predicted Pattern 2")
                )
                panel(fig, inner, a, e.iloc[0], chr(65 + row * len(COHORTS) + col), mort, title, g)
        save_figure(fig, "Figure_" + name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("results", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    OUT = args.output
    OUT.mkdir(exist_ok=True, parents=True)
    BALANCE = args.results / "balance.csv"
    main(args.results)
