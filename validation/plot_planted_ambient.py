#!/usr/bin/env python3
"""Draw man/figures/planted_ambient.png from validation/results/planted_ambient_per_split.csv.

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
fig.savefig("man/figures/planted_ambient.png", dpi=200, facecolor="white")
