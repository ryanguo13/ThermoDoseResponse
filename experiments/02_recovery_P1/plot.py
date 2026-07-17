#!/usr/bin/env python3
"""experiments/02_recovery_P1/plot.py — render the P1 recovery figure.

Reads the SIMULATED tables from run.jl (./results/) and renders fig_recovery_P1.{png,pdf}.
Run in the uv env:  uv run python experiments/02_recovery_P1/plot.py
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
BLUE, ORANGE, GREY = "#0072B2", "#E69F00", "#999999"

mpl.rcParams.update({
    "figure.dpi": 120, "savefig.dpi": 300,
    "font.size": 10, "axes.titlesize": 11, "axes.labelsize": 10,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.alpha": 0.25, "grid.linewidth": 0.6,
    "legend.frameon": False, "legend.fontsize": 8.5, "lines.linewidth": 1.8,
})

th = pd.read_csv(RES / "thresholds.csv")["theta"].values
bc = pd.read_csv(RES / "bulk_curve.csv")
sp = pd.read_csv(RES / "sigma_posterior.csv")["sigma_curve"].values
sd_single = th.std(ddof=1)

fig, (axA, axB) = plt.subplots(1, 2, figsize=(9.5, 4.0))

# ── A: single-cell thresholds predict the bulk curve (no fit) ──
axh = axA.twinx()
axh.hist(th, bins=30, color=GREY, alpha=0.30, density=True)
axh.set_ylabel("single-cell threshold density  p(θ)", color=GREY)
axh.tick_params(axis="y", colors=GREY)
axh.grid(False)
axh.spines["top"].set_visible(False)
axA.scatter(bc["x"], bc["R_measured"], s=14, color=BLUE, alpha=0.8,
            label="measured bulk  R", zorder=3)
axA.plot(bc["x"], bc["R_pred_singlecell"], color="black", lw=2,
         label="predicted from single-cell\n(mean, SD) — no fit", zorder=4)
axA.set_zorder(axh.get_zorder() + 1)
axA.patch.set_visible(False)
axA.set_xlabel("chemical potential μ  (≡ log-dose)")
axA.set_ylabel("response  R")
axA.set_title("A · single-cell thresholds predict the bulk curve")
axA.legend(loc="upper left")

# ── B: σ_curve posterior brackets SD(θ) ──
axB.hist(sp, bins=40, color=BLUE, alpha=0.5, density=True,
         label="σ_curve posterior (bulk fit)")
q = np.quantile(sp, [0.025, 0.975])
axB.axvspan(q[0], q[1], color=BLUE, alpha=0.12, label="95% CI")
axB.axvline(sd_single, color=ORANGE, lw=2, label=f"single-cell SD(θ) = {sd_single:.3f}")
axB.set_xlabel("curve width  σ_curve")
axB.set_ylabel("posterior density")
axB.set_title("B · σ_curve = SD(θ) recovered, no free params")
axB.legend(loc="upper left", fontsize=8)

fig.suptitle("P1 · single-cell activation-free-energy spread ↔ bulk dose–response width",
             fontsize=12.5, y=1.0)
fig.text(0.995, 0.005,
         "SIMULATED · experiment 02 · seed 20260717 · definitive P1 needs FRET data",
         ha="right", va="bottom", fontsize=7, color=GREY)
fig.tight_layout(rect=[0, 0.02, 1, 0.95])
for ext in ("png", "pdf"):
    fig.savefig(HERE / f"fig_recovery_P1.{ext}", bbox_inches="tight")
print("wrote", HERE / "fig_recovery_P1.png")
