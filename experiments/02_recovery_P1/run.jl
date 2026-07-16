# experiments/02_recovery_P1 — M4 (prediction P1)
# Single-cell thresholds → predict the bulk curve with NO free parameters after axis
# calibration. Primary demonstration is SYNTHETIC (known σ_θ → recover it from the
# simulated bulk curve); a public single-cell check is used only if data is found.
# Definitive P1 validation needs collaborator FRET data — FUTURE WORK, not a current claim.
# Refs: CLAUDE.md §2 (P1), §8; docs/theory.md §4 (P1); data/data_README.md §D.
#
# Reproducibility contract: single script, fixed RNG seed, results/figures written here.
# Julia writes results (CSV); Python (uv env) renders figures.
#
# using Random; Random.seed!(20260717)
#
# PLACEHOLDER — no logic at M0.
