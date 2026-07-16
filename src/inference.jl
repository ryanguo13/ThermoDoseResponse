# inference.jl — M4
# CND vs. thermodynamic-threshold model comparison (full Bayesian, Turing).
# Refs: CLAUDE.md §4 (M4), §5, §7 (Turing locked); docs/theory.md §3–§4.
#
# Given a dose–response dataset, fit competing generative models — the symmetric CND
# and thermodynamic-threshold variants (skewed / driven) — under Turing, and compare
# them (posterior parameters + model comparison). Returns, for a dataset:
# activation-free-energy parameters (θ₀, σ_θ), a nonequilibrium asymmetry index, and
# the model comparison.
#
# Planned API (M4):
#     fit_bayesian(model, data)      -> posterior over (θ₀, σ_θ, asymmetry, …)
#     compare_models(data, models)   -> model-comparison summary
#
# PLACEHOLDER — no implementation at M0.
