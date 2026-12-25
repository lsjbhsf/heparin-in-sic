from pathlib import Path

__version__ = "2.1.0"

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator, MultipleLocator
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
from threadpoolctl import threadpool_limits

COLORS = ["#00BA38", "#619CFF", "#F8766D"]
W, H = 1394, 787
PX = 4319 / W * 72 / 300


def smooth(a, v):
    t = a.bin.to_numpy() * 6
    y = a[v].to_numpy()
    index, _ = pd.factorize(a.stay_id)
    grid = np.linspace(t.min(), t.max(), 97)
    m = []
    err = []
    for hour in grid:
        delta = (t - hour) / 54
        w = (1 - np.minimum(1, np.abs(delta)) ** 3) ** 3
        x = np.column_stack([np.ones(len(y)), delta, delta**2])
        a1 = np.linalg.pinv(x.T @ (w[:, None] * x)) @ (w[:, None] * x).T
        coef = a1 @ y
        u = np.bincount(index, weights=a1[0] * (y - x @ coef))
        m.append(coef[0])
        err.append(1.96 * np.sqrt(u @ u))
    return grid, np.asarray(m), np.asarray(err)


def draw(frames, out):
    plt.rcParams.update(
        {
            "font.family": "Arial",
            "font.weight": "bold",
            "axes.labelweight": "bold",
            "axes.axisbelow": True,
        }
    )
    fig = plt.figure(figsize=(4319 / 300, 4319 / 300 * H / W), dpi=300, facecolor="white")

    def text(x, y, s, size, ha="center"):
        fig.text(x / W, 1 - y / H, s, fontsize=size * PX, ha=ha, va="center", color="black")

    def rect(x, y, w, h, fc, ec="none", lw=0):
        fig.add_artist(
            Rectangle(
                (x / W, 1 - (y + h) / H),
                w / W,
                h / H,
                transform=fig.transFigure,
                facecolor=fc,
                edgecolor=ec,
                linewidth=lw * PX,
            )
        )

    for i, (name, z) in enumerate(frames):
        z = z.dropna(subset=["pattern"]).reset_index()
        top = [67, 430][i]
        right = [95, 458][i]
        text(32, [35, 408][i], chr(65 + 2 * i), 23, "left")
        text(512, [42, 408][i], chr(66 + 2 * i), 23, "left")
        for j, v in enumerate(["score", "PLT", "INR", "mSOFA"]):
            x = [74, 576, 853, 1117][j]
            width = [416, 240, 240, 240][j]
            upper = top if not j else right
            height = 287 if not j else 236
            ax = fig.add_axes([x / W, 1 - (upper + height) / H, width / W, height / H])
            with threadpool_limits(1):
                for k, c in enumerate(COLORS, 1):
                    t, m, e = smooth(z[z.pattern.eq(k)], v)
                    if j:
                        ax.fill_between(t, m - e, m + e, color=c, alpha=0.15, lw=0)
                    ax.plot(t, m, color=c, lw=PX * (3.25 if not j else 3.5), solid_capstyle="butt")
            ax.set_xlim(-4.8, 100.8)
            ax.set_xticks([0, 25, 50, 75, 100])
            ax.tick_params(
                length=0,
                pad=PX * (4 if not j else 7),
                labelsize=PX * (11 if not j else 15),
                labelcolor="#444444",
            )
            step = [[1, 30, 0.5, 1], [1, 50, 0.5, 2]][i][j]
            ax.yaxis.set_major_locator(MultipleLocator(step))
            if not j:
                low, high = ax.get_ylim()
                ax.set_ylim(min(low, 1.94), max(high, [6.04, 5.9][i]))
            ax.grid(color="#ECECEC", linewidth=PX * (1 if not j else 1.4))
            for s in ax.spines.values():
                s.set_linewidth(PX * (1.4 if not j else 1.8))
            if not j:
                ax.xaxis.set_minor_locator(AutoMinorLocator(2))
                ax.yaxis.set_minor_locator(AutoMinorLocator(2))
                ax.tick_params(which="minor", length=0)
                ax.grid(which="minor", color="#F3F3F3", linewidth=PX * 0.75)
                ax.set_xlabel("Hours", fontsize=11 * PX, labelpad=1 * PX)
                ax.set_ylabel("SIC score", fontsize=11 * PX, labelpad=2 * PX)
            else:
                rect(x, upper - 27, width, 25, "#E5E5E5", "black", 1.8)
                text(x + width / 2, upper - 14, v, 15)
                if j == 1:
                    ax.set_ylabel("Values", fontsize=15 * PX, labelpad=2 * PX)
                if j == 2:
                    ax.set_xlabel("Hours", fontsize=15 * PX, labelpad=2 * PX)
        y = right + 306
        for k, c in enumerate(COLORS):
            x = 815 + k * 114
            rect(x, y - 7, 13, 14, tuple([*plt.matplotlib.colors.to_rgb(c), 0.15]))
            fig.add_artist(
                Line2D(
                    [x / W, (x + 13) / W],
                    [1 - y / H] * 2,
                    transform=fig.transFigure,
                    color=c,
                    lw=3.2 * PX,
                    solid_capstyle="butt",
                )
            )
            text(x + 21, y, "Pattern " + str(k + 1), 15, "left")
    out = Path(out)
    out.mkdir(exist_ok=True, parents=True)
    fig.savefig(out / "Figure_3_revised.tif", dpi=300, pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)

def aligned_data(data, labels, code, source):
    tag = ""
    classes = pd.read_csv(
        labels / f"{code}_SIC_Phenotypes_k3_3dots96h{tag}_all.csv",
        usecols=["stay_id", "Final_Clinical_Class"],
        dtype={"stay_id": str},
    )
    classes.stay_id = classes.stay_id.str.strip().str.replace(r"\.0$", "", regex=True)
    pattern = classes.set_index("stay_id", verify_integrity=True).Final_Clinical_Class
    raw = pd.read_csv(
        data / source,
        usecols=["stay_id", "time_hours", "variable_name", "value"],
        dtype={"stay_id": str},
        low_memory=False,
    )
    raw.stay_id = raw.stay_id.str.strip().str.replace(r"\.0$", "", regex=True)
    raw = raw[raw.time_hours.between(0, 96) & raw.stay_id.isin(pattern.index)].copy()
    raw["bin"] = raw.time_hours // 6
    raw["value"] = pd.to_numeric(raw.value, errors="coerce")
    raw.loc[raw.variable_name == "PLT", "value"] *= -1
    obs = raw.groupby(["stay_id", "bin", "variable_name"]).value.max().unstack()
    final_bin = obs.reset_index().groupby("stay_id").bin.max()
    idx = pd.MultiIndex.from_product([final_bin.index, range(17)], names=["stay_id", "bin"])
    idx = idx[idx.get_level_values(1) <= final_bin.reindex(idx.get_level_values(0)).to_numpy()]
    z = obs.reindex(idx)[["PLT", "INR", "mSOFA"]]
    z.PLT *= -1
    ids = z.index.get_level_values(0).to_numpy()
    for key in z:
        present = z[key].notna()
        group = (present | (ids != np.roll(ids, 1))).cumsum()
        missing = (~present).groupby(group).transform("sum")
        z[key] = z[key].groupby(level=0).ffill().where(present | missing.le(2))
    z = z.dropna()
    z = z[z.groupby(level=0).PLT.transform("size") >= 3].copy()
    z["score"] = (
        (z.PLT < 100).astype(int)
        + (z.PLT < 150)
        + (z.INR > 1.4)
        + (z.INR > 1.2)
        + (z.mSOFA >= 2)
        + (z.mSOFA >= 1)
    )
    z["pattern"] = z.index.get_level_values(0).map(pattern)
    covered = set(z.index.get_level_values(0))
    if covered != set(raw.stay_id):
        raise ValueError(f"Invalid aligned laboratory records for {code}")
    unmatched = len(set(pattern.index) - covered)
    if unmatched:
        print(f"{code}: {unmatched} unlinked trajectory labels")
    if set(z.pattern.unique()) != {1, 2, 3}:
        raise ValueError(f"Invalid trajectory assignments for {code}")
    return z


if __name__ == "__main__":
    import sys
    data, labels, output = map(Path, sys.argv[1:])
    frames = [
        (name, aligned_data(data, labels, code, source))
        for name, code, source in [
            ("MIMIC-IV", "mimic", "mimic_lab_level_all.csv"),
            ("eICU", "eicu", "eicu_lab_level_enlarge.csv"),
        ]
    ]
    draw(frames, output)
