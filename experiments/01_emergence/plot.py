#!/usr/bin/env python3
"""experiments/01_emergence/plot.py — render the M2 foundational figure.

Reads the SIMULATED result tables written by run.jl (./results/) and renders
fig_emergence.{png,pdf} in this folder. Does no science itself (CLAUDE.md §7).

Run in the uv env:  uv run python experiments/01_emergence/plot.py
"""
from pathlib import Path
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
RES = HERE / "results"

# Okabe–Ito colorblind-safe palette
BLUE, ORANGE, VERMILLION, GREY = "#0072B2", "#E69F00", "#D55E00", "#999999"

mpl.rcParams.update({
    "figure.dpi": 120, "savefig.dpi": 300,
    "font.size": 10, "axes.titlesize": 11, "axes.labelsize": 10,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.alpha": 0.25, "grid.linewidth": 0.6,
    "legend.frameon": False, "legend.fontsize": 8.5,
    "lines.linewidth": 1.8,
})


def rd(name):
    return pd.read_csv(RES / name)


fig, axes = plt.subplots(2, 2, figsize=(9.5, 7.2))
(axA, axB), (axC1, axC2) = axes

# ── A: emergence — one Gaussian ensemble → CND ──
A = rd("A_emergence_curve.csv")
th = rd("A_thresholds.csv")
axh = axA.twinx()
axh.hist(th["theta"], bins=40, color=GREY, alpha=0.30, density=True)
axh.set_ylabel("threshold density  p(θ)", color=GREY)
axh.tick_params(axis="y", colors=GREY)
axh.grid(False)
axh.spines["top"].set_visible(False)
axA.scatter(A["mu"], A["R_ensemble"], s=10, color=BLUE, alpha=0.7,
            label="ensemble  R(μ)", zorder=3)
axA.plot(A["mu"], A["R_cndfit"], color="black", label="CND fit", zorder=4)
axA.set_zorder(axh.get_zorder() + 1)
axA.patch.set_visible(False)
axA.set_xlabel("chemical potential μ  (≡ log-dose)")
axA.set_ylabel("response  R")
axA.set_title("A · Gaussian-threshold ensemble → CND")
axA.legend(loc="upper left")

# ── B: σ_curve = SD(θ) recovery ──
B = rd("B_sigma_recovery.csv")
lim = [B["sigma_theta"].min() - 0.05, B["sigma_theta"].max() + 0.05]
axB.plot(lim, lim, ls="--", color=GREY, label="identity")
axB.errorbar(B["sigma_theta"], B["sigma_curve_mean"], yerr=B["sigma_curve_sd"],
             fmt="o", ms=5, color=BLUE, capsize=2, label="fitted σ_curve")
axB.set_xlabel("SD of thresholds  σ_θ")
axB.set_ylabel("fitted curve width  σ_curve")
axB.set_title("B · σ_curve = SD(θ)  (prediction P1)")
axB.legend(loc="upper left")
axB.set_aspect("equal", adjustable="box")

# ── C/D: when the CND holds vs. fails ──
series = [("gaussian", BLUE), ("skewed", ORANGE), ("bimodal", VERMILLION)]
summ = rd("C_misfit_summary.csv").set_index("dist")
for name, col in series:
    d = rd(f"C_{name}.csv")
    mr = summ.loc[name, "max_resid"]
    axC1.plot(d["mu"], d["R_pop"], color=col, label=name)
    axC1.plot(d["mu"], d["R_cndfit"], color=col, ls=":", lw=1.2)
    axC2.plot(d["mu"], d["resid"], color=col, label=f"{name}  (max|Δ| = {mr:.3f})")
axC1.set_xlabel("chemical potential μ")
axC1.set_ylabel("response  R")
axC1.set_title("C · when the CND holds vs. fails\n(solid: true ensemble · dotted: best-fit CND)")
axC1.legend(loc="upper left")
axC2.axhline(0, color=GREY, lw=0.8)
axC2.set_xlabel("chemical potential μ")
axC2.set_ylabel("R − CND fit  (residual)")
axC2.set_title("D · CND-fit residuals")
axC2.legend(loc="upper left")

fig.suptitle("Emergence of the CND dose–response law from an ensemble of thermodynamic switches",
             fontsize=12.5, y=0.995)
fig.text(0.995, 0.005, "SIMULATED · ThermoDoseResponse experiment 01 · seed 20260717",
         ha="right", va="bottom", fontsize=7.5, color=GREY)
fig.tight_layout(rect=[0, 0.01, 1, 0.98])
for ext in ("png", "pdf"):
    fig.savefig(HERE / f"fig_emergence.{ext}", bbox_inches="tight")
print("wrote", HERE / "fig_emergence.png")
