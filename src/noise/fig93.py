"""Plot the grid and observed power curves for Figure 4."""

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, NullLocator
from matplotlib.lines import Line2D
from pathlib import Path
import numpy as np
import pandas as pd

o = Path("analysis")
g = pd.read_csv(o / "grid.csv")
c = pd.read_csv(o / "curves.csv", dtype={"arm": str})
c = c[(c["null"] == 0) & (c.dataset == "Retail")]
mpl.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 7,
        "axes.labelcolor": "#152E42",
        "axes.edgecolor": "#8D9DAB",
        "axes.linewidth": 0.55,
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.axisbelow": True,
        "xtick.color": "#2B4050",
        "ytick.color": "#2B4050",
        "legend.frameon": False,
        "legend.fontsize": 6.6,
        "legend.labelcolor": "#152E42",
        "lines.solid_capstyle": "round",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "mathtext.fontset": "dejavusans",
    }
)
f, ax = plt.subplots(1, 3, figsize=(7.12, 1.84))
f.subplots_adjust(left=0.055, right=0.986, bottom=0.199, top=0.730, wspace=0.313)
navy = "#1C354A"
blue = "#126697"
green = "#078571"
rust = "#C54B12"
violet = "#76478C"


def col(ax, title):
    ax.text(
        -0.144,
        1.38,
        title,
        ha="left",
        va="center",
        weight="bold",
        fontsize=7.34,
        color=navy,
        transform=ax.transAxes,
        clip_on=False,
    )
    ax.grid(axis="y", color="#CAD5DD", lw=0.46)
    ax.tick_params(which="major", pad=2, length=2, width=0.54, labelsize=6.7)
    ax.xaxis.labelpad = 2
    ax.yaxis.labelpad = 1
    ax.xaxis.set_minor_locator(NullLocator())
    ax.yaxis.set_minor_locator(NullLocator())


def legend(a, items, cols, pad):
    a.legend(
        handles=items,
        loc="center",
        bbox_to_anchor=(0.48, 1.174),
        ncol=cols,
        handlelength=1.17,
        handletextpad=0.31,
        columnspacing=pad,
        borderaxespad=0,
        borderpad=0,
        markerscale=0.92,
    )


def power(a):
    a.set_ylim(-1, 102)
    a.set_yticks([0, 20, 40, 60, 80, 100])
    a.axhline(80, color="#586675", lw=0.7, ls=(0, (3, 2)), zorder=1)


def series(tag, sc="fixed"):
    if tag == "1000":
        sc = "fixed"
    z = c[(c.arm == tag) & (c.scorer == sc)].sort_values("B")
    assert list(z.B) == list(range(1, 129))
    return z


a = ax[0]
a.set_xscale("log", base=2)
a.set_yscale("log", base=2)
col(a, "(a) Candidates and privacy level")
a.set_xlim(0.72, 172)
a.set_ylim(3.4, 660)
a.set_xticks([1, 4, 16, 64, 128], ["1", "4", "16", "64", "128"])
a.set_yticks([4, 16, 64, 256, 512], ["4", "16", "64", "256", "512"])
a.set_xlabel("Candidates per group " + r"$k$")
a.set_ylabel("Calls to 80%")
leg = []
for e, co, m, ls, lab in zip(
    [0.125, 0.25, 0.5, 1],
    [violet, rust, blue, green],
    ["s", "^", "o", "D"],
    ["-", (0, (3, 1)), "-", (0, (1.6, 1))],
    [".125", ".25", ".5", "1"],
):
    z = g[g.eps == e].sort_values("k")
    assert len(z) == 5
    a.errorbar(
        z.k,
        z.B80,
        yerr=[z.B80 - z.lower, z.upper - z.B80],
        color=co,
        marker=m,
        lw=1.02,
        ls=ls,
        ms=3.55 if e != 1 else 2.7,
        mfc="white" if e == 0.5 else co,
        mew=0.7,
        capsize=1.4,
        elinewidth=0.65,
    )
    leg.append(
        Line2D(
            [],
            [],
            color=co,
            lw=1.2,
            ls=ls,
            marker=m,
            ms=3.6,
            mew=0.6,
            mfc="white" if e == 0.5 else co,
            label=lab,
        )
    )
leg.insert(0, Line2D([], [], ls="none", label=r"$\epsilon$"))
legend(a, leg, 5, 0.65)
a = ax[1]
col(a, "(b) Retail with a fixed predictor")
power(a)
a.set_xlim(0.5, 30.55)
a.set_xticks([1, 6, 12, 18, 24, 30])
a.set_xlabel("Calls")
a.set_ylabel("Power (%)")
leg = []
for tag, co, m, ls, label in [
    ("group", green, "D", "-", "Group"),
    ("1000", blue, "o", (0, (3, 1.3)), "1"),
    ("1250", rust, "^", "-", "1.25"),
    ("1500", violet, "s", (0, (1.8, 1)), "1.5"),
]:
    z = series(tag).iloc[:30]
    a.fill_between(z.B, z.lo, z.hi, facecolor=co, alpha=0.15, linewidth=0)
    a.plot(
        z.B,
        z.power,
        c=co,
        ls=ls,
        lw=1.22,
        marker=m,
        markevery=[0, 2, 5, 11, 17, 21, 29],
        ms=2.90,
        mew=0.35,
        mfc=co,
    )
    leg.append(Line2D([], [], color=co, lw=1.15, ls=ls, marker=m, ms=3.4, mew=0.45, label=label))
legend(a, leg, 4, 0.79)
a = ax[2]
col(a, "(c) Retail at 30 calls")
power(a)
a.set_xlim(0.70, 1.80)
a.set_xticks([0.75, 1, 1.25, 1.5, 1.75], ["0.75", "1", "1.25", "1.5", "1.75"])
a.set_xlabel(r"Actual scale / default scale  $\lambda$")
a.set_ylabel("Power (%)")
leg = []
for sc, co, m, ls, lab in [
    ("matched", green, "s", (0, (3, 1.1)), "Matched predictor"),
    ("fixed", blue, "o", "-", "Fixed"),
]:
    tags = ["750", "875", "1000", "1125", "1250", "1375", "1500", "1750"]
    y = np.stack([series(t, sc).iloc[29][["power", "lo", "hi"]].to_numpy(float) for t in tags])
    x = np.asarray(tags, dtype=float) / 1000
    a.errorbar(
        x,
        y[:, 0],
        yerr=[y[:, 0] - y[:, 1], y[:, 2] - y[:, 0]],
        color=co,
        linestyle=ls,
        marker=m,
        lw=1.20,
        ms=4 if sc == "matched" else 2.77,
        mew=0.70,
        mfc="white" if sc == "matched" else co,
        capsize=1.5,
        elinewidth=0.77,
    )
    leg.append(
        Line2D(
            [],
            [],
            color=co,
            lw=1.2,
            ls=ls,
            marker=m,
            ms=3.7,
            mew=0.7,
            mfc="white" if sc == "matched" else co,
            label=lab,
        )
    )
legend(a, leg[::-1], 2, 1.95)
f.savefig(
    o / "noise-power.pdf",
    metadata={
        "Title": "Candidate count, noise laws and audit power",
        "CreationDate": None,
        "Creator": "Matplotlib",
        "Author": None,
    },
)
f.savefig(o / "view-figure4.png", dpi=210)
print("Wrote vector and inspection proof at", o)
