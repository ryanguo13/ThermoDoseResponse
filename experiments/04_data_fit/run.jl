# experiments/04_data_fit — M4 (public-data fit + model comparison)
# Fit CND vs. thermodynamic-threshold models to PUBLIC insulin/AKT dose–response data
# (Turing, full Bayesian); report θ₀, σ_θ, asymmetry index, and the model comparison.
# Refs: CLAUDE.md §4 (M4), §7 (Turing), §8; docs/theory.md §3–§4; data/data_README.md §B (B1/B2).
#
# Data policy (CLAUDE.md §8): public data only; record provenance + license per source;
# label every reported number public-data-derived / simulated / conjectured.
#
# Reproducibility contract: single script, fixed RNG seed, results/figures written here.
# Julia writes results (CSV); Python (uv env) renders figures.
#
# using Random; Random.seed!(20260717)
#
# PLACEHOLDER — no logic at M0.
