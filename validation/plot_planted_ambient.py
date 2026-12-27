#!/usr/bin/env python3
"""Draw the two figures of the planted-ambient benchmark (BENCHMARK.md, section 3f).

  man/figures/planted_ambient.png                 real and false genes reported, mean of 24 splits
  validation/results/planted_ambient_splits.png   false discovery proportion and power, every split

Run from the repository root: python3 validation/plot_planted_ambient.py
Needs numpy, pandas and matplotlib. High dose only (about 15% planted ambient RNA).
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

plt.rcParams.update({"font.size": 11, "axes.titlesize": 11, "axes.labelsize": 11, "xtick.labelsize": 9,
                     "ytick.labelsize": 10, "axes.spines.top": False, "axes.spines.right": False})
D = pd.read_csv("validation/results/planted_ambient_per_split.csv")
D = D[D.condition == "high"]


def count(x):
    return "<1" if 0 < x < 1 else str(int(round(x, 6) + 0.5))


def counts_figure():
    rows = [("ambient_de", "ambient_de (Decant)"), ("SoupX + edgeR", "SoupX, then edgeR"),
            ("DecontX + edgeR", "DecontX, then edgeR"), ("Decant + edgeR", "decant(), then edgeR"),
            ("ambient filter (OSCA)", "edgeR, then ambient filter"), ("FastCAR + edgeR", "FastCAR, then edgeR"),
            ("edgeR, uncorrected", "edgeR, ambient RNA ignored"), ("reference: nothing planted", "Reference: no RNA added")]
    types = [("Astrocyte", "Astrocytes"), ("Oligodendrocyte", "Oligodendrocytes"), ("Microglia", "Microglia (too few nuclei)")]
    y = np.array([8.4, 7.4, 6.4, 5.4, 4.4, 3.4, 2.4, 0.9])
    fig, ax = plt.subplots(1, 3, figsize=(10, 4.3), sharey=True, sharex=True, layout="constrained")
    for a, (t, title) in zip(ax, types):
        for k, (name, _) in enumerate(rows):
            d = D[(D.type == t) & (D.method == name)]
            assert len(d) == 24
            real, false = 200 * d.power.mean(), d.false_hits.mean()
            a.barh(y[k], real, height=0.62, color="#1F6FA8", label="truly changed" if k == 0 and a is ax[0] else None)
            a.barh(y[k], false, left=real, height=0.62, color="#F3C6AE", edgecolor="#B8400E", hatch="////", lw=0.8,
                   label="false" if k == 0 and a is ax[0] else None)
            a.text(real + false + 5, y[k], f"{count(real)} real, {count(false)} false", va="center", fontsize=9,
                   fontweight="bold" if k == 0 else "normal")
        a.set_title(title, loc="left")
        a.axhline(1.65, color="#BBBBBB", lw=0.8)
        a.set_xlim(0, 330)
        a.set_xticks([0, 50, 100, 150, 200])
        a.set_ylim(0.3, 9)
        a.tick_params(axis="y", length=0)
    ax[0].set_yticks(y, [label for _, label in rows])
    ax[1].set_xlabel("Genes reported as differentially expressed (200 truly changed)")
    fig.legend(loc="outside upper center", ncols=2, frameon=False)
    fig.savefig("man/figures/planted_ambient.png", dpi=200, facecolor="white")


def splits_figure():
    METHODS = [("ambient_de", "ambient_de (Decant)"), ("SoupX + edgeR", "SoupX, then edgeR"),
               ("DecontX + edgeR", "DecontX, then edgeR"), ("Decant + edgeR", "Decant correction, then edgeR"),
               ("ambient filter (OSCA)", "edgeR + ambient filter"), ("FastCAR + edgeR", "FastCAR, then edgeR"),
               ("edgeR, uncorrected", "edgeR, uncorrected"), ("reference: nothing planted", "Reference: no RNA added")]
    TYPES = [("Astrocyte", "Astrocytes"), ("Oligodendrocyte", "Oligodendrocytes"), ("Microglia", "Microglia (few nuclei)")]
    y = np.arange(len(METHODS))[::-1]
    fig, ax = plt.subplots(2, 3, figsize=(7.6, 6.0), sharey=True, sharex="row", layout="constrained")
    for j, (t, title) in enumerate(TYPES):
        for i, m in enumerate(["fdp", "power"]):
            a = ax[i, j]
            for k, (name, _) in enumerate(METHODS):
                v = np.sort(D[(D.type == t) & (D.method == name)][m].values)
                assert len(v) == 24
                ref = name.startswith("reference")
                c = "#C4511D" if k == 0 else ("#9A9A9A" if ref else "#6B6B6B")
                a.scatter(v, y[k] + np.linspace(-0.26, 0.26, 24), s=6, color=c, alpha=0.35, lw=0, zorder=2)
                a.scatter(v.mean(), y[k], s=52, color="white" if ref else c, edgecolor=c if ref else "white",
                          lw=1.2, marker="D" if k == 0 else "o", zorder=4)
            a.grid(axis="x", color="#E6E6E6", lw=0.7)
            a.set_axisbelow(True)
            a.set_ylim(-0.6, 7.6)
        ax[0, j].set_title(title, loc="left")
        ax[0, j].axvline(0.10, color="black", lw=1, ls=(0, (4, 3)), zorder=1)
    ax[0, 0].set_xlim(-0.05, 1.05)
    ax[0, 0].set_xticks([0, .25, .5, .75, 1], ["0", "25", "50", "75", "100"])
    ax[1, 0].set_xlim(-0.05, 0.85)
    ax[1, 0].set_xticks([0, .2, .4, .6, .8], ["0", "20", "40", "60", "80"])
    ax[0, 0].set_yticks(y, [label for _, label in METHODS])
    ax[0, 1].set_xlabel("False calls among all calls (%), lower is better; dashed line = 10% limit")
    ax[1, 1].set_xlabel("True two-fold changes found (%), higher is better")
    fig.savefig("validation/results/planted_ambient_splits.png", dpi=200, facecolor="white")


counts_figure()
splits_figure()
