# asymmetry.jl — M3
# P3 nonequilibrium asymmetry index: departure of the dose–response curve from the
# symmetric CND, as a readout of distance from equilibrium.
# Refs: CLAUDE.md §2 (P3); docs/theory.md §4 (P3 [conjecture]); docs/P3_nonequilibrium_derivation.md.
#
# Under a sustained drive the effective threshold distribution p(θ) shifts and SKEWS;
# the residuals of a CND fit then measure how far from equilibrium the module operates.
# This module quantifies that: an asymmetry index from CND-fit residuals, tested against
# ΔG_drive / entropy production from nonequilibrium.jl to establish the P3 scaling law.
#
# Planned API (M3):
#     asymmetry_index(x10, R)        -> scalar skew/residual measure vs. best-fit CND
#     asymmetry_vs_dissipation(...)  -> the P3 scaling curve (index vs. ΔG_drive)
#
# STATUS: CONJECTURE (P3). Equilibrium limit ΔG_drive→0 must recover index→0 (symmetric
# CND). Do NOT present the scaling law as established until derived + numerically confirmed.
#
# PLACEHOLDER — no implementation at M0.
