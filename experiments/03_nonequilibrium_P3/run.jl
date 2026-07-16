# experiments/03_nonequilibrium_P3 — M3 (novel contribution, prediction P3)
# Sweep the drive ΔG_drive; show the CND → asymmetric transition; establish the
# dissipation ⇔ asymmetry scaling (P3). Refs: CLAUDE.md §4 (M3); docs/theory.md §4 (P3
# [conjecture]); docs/P3_nonequilibrium_derivation.md.
#
# STATUS: P3 scaling is a CONJECTURE to be DERIVED + numerically confirmed — label results
# accordingly (CLAUDE.md §6, §8 golden rule). Equilibrium limit ΔG_drive→0 must recover a
# symmetric CND (asymmetry index → 0).
#
# Reproducibility contract: single script, fixed RNG seed, results/figures written here.
# Julia writes results (CSV); Python (uv env) renders figures.
#
# using Random; Random.seed!(20260717)
#
# PLACEHOLDER — no logic at M0.
