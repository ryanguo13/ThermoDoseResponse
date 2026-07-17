#!/usr/bin/env python3
"""experiments/04_data_fit/plot.py — render the M4 model-comparison figure.

Reads the PUBLIC-MODEL-DERIVED result tables from run.jl (./results/) and renders
fig_data_fit.{png,pdf}. Run in the uv env:  uv run python experiments/04_data_fit/plot.py
"""
import re
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
BLUE, ORANGE, VERM, GREY = "#0072B2", "#E69F00", "#D55E00", "#999999"

mpl.rcParams.update({
    "figure.dpi": 120, "savefig.dpi": 300,
    "font.size": 10, "axes.titlesize": 11, "axes.labelsize": 10,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.alpha": 0.25, "grid.linewidth": 0.6,
    "legend.frameon": False, "legend.fontsize": 8.5, "lines.linewidth": 1.8,
})

dr = pd.read_csv(RES / "doseresponse.csv")
fc = pd.read_csv(RES / "fit_curves.csv")
ep = pd.read_csv(RES / "eps_posterior.csv")["eps"].values
summary = (RES / "fit_summary.txt").read_text()


def grab(pat, default=""):
    m = re.search(pat, summary)
    return m.group(1) if m else default


favored = grab(r"favored=(\w+)")
waic_delta = grab(r"delta=([-\d.eE]+)")

fig, (axA, axB) = plt.subplots(1, 2, figsize=(9.5, 4.0))

# ── A: dose–response + both fits ──
axA.scatter(dr["logdose"], dr["R_measured"], s=22, color=BLUE, alpha=0.85, zorder=3,
            label="model-derived R (norm. peak pAKT)")
axA.plot(fc["x"], fc["R_cnd"], color="black", lw=2, label="CND fit", zorder=4)
axA.plot(fc["x"], fc["R_skew"], color=VERM, lw=1.6, ls="--", label="skew-CND fit", zorder=5)
axA.set_xlabel("log₁₀  insulin dose")
axA.set_ylabel("response  R  (norm. peak pAKT)")
axA.set_title("A · Kubota2012 insulin→pAKT: CND vs skew-CND")
axA.legend(loc="upper left")

# ── B: skew ε posterior + model comparison ──
axB.hist(ep, bins=40, color=ORANGE, alpha=0.6, density=True, label="skew ε posterior")
q = np.quantile(ep, [0.025, 0.975])
axB.axvspan(q[0], q[1], color=ORANGE, alpha=0.15, label="95% CI")
axB.axvline(0, color=GREY, lw=1.5, ls=":", label="ε = 0 (symmetric CND)")
axB.set_xlabel("skew parameter  ε")
axB.set_ylabel("posterior density")
axB.set_title("B · is the curve skewed?  (ε ≠ 0 ⇒ asymmetric)")
axB.legend(loc="upper left", fontsize=8)
if favored:
    txt = f"favors {favored}-CND"
    if waic_delta:
        txt += f"\nΔWAIC = {float(waic_delta):.1f}"
    axB.text(0.97, 0.55, txt, transform=axB.transAxes, ha="right", va="center",
             fontsize=9, color="black",
             bbox=dict(boxstyle="round", fc="white", ec=GREY, alpha=0.85))

fig.suptitle("M4 · CND vs skew-CND on a public-model-derived insulin→AKT dose–response",
             fontsize=12, y=1.0)
fig.text(0.995, 0.005,
         "PUBLIC-MODEL-DERIVED (Kubota2012 · BioModels MODEL1204060000) · SIMULATED",
         ha="right", va="bottom", fontsize=7, color=GREY)
fig.tight_layout(rect=[0, 0.02, 1, 0.95])
for ext in ("png", "pdf"):
    fig.savefig(HERE / f"fig_data_fit.{ext}", bbox_inches="tight")
print("wrote", HERE / "fig_data_fit.png")
