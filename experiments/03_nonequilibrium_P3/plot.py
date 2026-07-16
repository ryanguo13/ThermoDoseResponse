#!/usr/bin/env python3
"""experiments/03_nonequilibrium_P3/plot.py — render the M3 (P3) figure.

Reads the SIMULATED result tables from run.jl (./results/) and renders
fig_nonequilibrium.{png,pdf}. Does no science itself (CLAUDE.md §7).

Run in the uv env:  uv run python experiments/03_nonequilibrium_P3/plot.py
"""
from pathlib import Path
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
RES = HERE / "results"

BLUE, ORANGE, VERMILLION, GREEN, GREY = "#0072B2", "#E69F00", "#D55E00", "#009E73", "#999999"
DRIVE = [BLUE, GREEN, ORANGE, VERMILLION]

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
(axA, axB), (axC, axD) = axes

# ── A: R1 two-state — drive shifts the threshold, no skew ──
A = rd("A_twostate_curves.csv")
drive_cols = [c for c in A.columns if c.startswith("R_A")]
for col, color in zip(drive_cols, DRIVE):
    Aval = col.replace("R_A", "")
    axA.plot(A["u"], A[col], color=color, label=f"A = {float(Aval):.0f}")
axA.set_xlabel("input  u = μ − θ  (RT units)")
axA.set_ylabel("response  R")
axA.set_title("A · R1 two-state switch: drive shifts threshold (no skew)")
axA.legend(loc="upper left", title="drive A")

# inset: θ_eff shift vs A is linear, slope −χ
sh = rd("A_theta_shift.csv")
axin = axA.inset_axes([0.60, 0.12, 0.36, 0.40])
axin.plot(sh["A"], sh["linear_minus_chiA"], color=GREY, ls="--", lw=1.2)
axin.plot(sh["A"], sh["u_star"], color="black", lw=1.4)
axin.set_title("u*(A)  (slope −χ)", fontsize=8)
axin.tick_params(labelsize=7)
axin.grid(alpha=0.2)

# ── B: R1 dissipation peaks at the midpoint ──
B = rd("B_dissipation.csv")
for col, color in zip([c for c in B.columns if c.startswith("Phi_A")], [GREEN, ORANGE, VERMILLION]):
    Aval = col.replace("Phi_A", "")
    axB.plot(B["u"], B[col], color=color, label=f"A = {float(Aval):.1f}")
axB.set_xlabel("input  u = μ − θ  (RT units)")
axB.set_ylabel("dissipation  Φ = A·J")
axB.set_title("B · R1′ dissipation peaks at the dose–response midpoint")
axB.legend(loc="upper left", title="drive A")

# ── C: R3 drive-dependent skew, linear near equilibrium ──
CD = rd("CD_scaling.csv")
ymax = CD["dskew"].max() * 1.2
near = CD[CD["A"] <= 0.3]                      # near-equilibrium tangent only
slope0 = CD["dskew"].iloc[1] / CD["A"].iloc[1]
axC.plot(near["A"], slope0 * near["A"], color=GREY, ls="--", lw=1.4, label="linear (∝ A), near eq.")
axC.plot(CD["A"], CD["dskew"], "o-", color=VERMILLION, ms=4, label="Δskew(A)")
axC.set_ylim(-0.03, ymax)
axC.set_xlabel("drive  A = Δμ_ATP  (RT units)")
axC.set_ylabel("Δskew(A) = skew(A) − skew(0)")
axC.set_title("C · R3 drive-dependent skew (linear near equilibrium, then saturates)")
axC.legend(loc="lower right")

# ── D: R4 asymmetry ∝ √dissipation ──
kD = CD["dskew"].iloc[1] / CD["sqrtPhi"].iloc[1]
axD.plot(near["sqrtPhi"], kD * near["sqrtPhi"], color=GREY, ls="--", lw=1.4, label="linear (∝ √Φ), near eq.")
axD.plot(CD["sqrtPhi"], CD["dskew"], "o-", color=BLUE, ms=4, label="Δskew")
axD.set_ylim(-0.03, ymax)
axD.set_xlabel("√dissipation   √Φ")
axD.set_ylabel("Δskew")
axD.set_title("D · R4 asymmetry ∝ √dissipation near equilibrium")
axD.legend(loc="lower right")

fig.suptitle("Nonequilibrium drive breaks CND symmetry — the P3 signatures",
             fontsize=12.5, y=0.995)
fig.text(0.995, 0.005, "SIMULATED (derived closed forms) · ThermoDoseResponse experiment 03",
         ha="right", va="bottom", fontsize=7.5, color=GREY)
fig.tight_layout(rect=[0, 0.01, 1, 0.98])
for ext in ("png", "pdf"):
    fig.savefig(HERE / f"fig_nonequilibrium.{ext}", bbox_inches="tight")
print("wrote", HERE / "fig_nonequilibrium.png")
