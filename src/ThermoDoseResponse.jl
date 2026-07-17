module ThermoDoseResponse

# ThermoDoseResponse.jl
# Thermodynamic foundation of the logarithmic dose–response curve.
# See CLAUDE.md (spec) and docs/theory.md (derivations, symbol table).
#
# Milestone status (CLAUDE.md §4 roadmap):
#   chempotential.jl   M1  ✔ implemented — μ = μ° + RT·ln(c); unit-safe log-dose ⇔ μ
#   cnd.jl             M1  ✔ implemented — cumulative-normal dose–response + fit
#   kinetics.jl        M2  ✔ implemented — Wegscheider/Haldane detailed-balance test (Catalyst)
#   ensemble.jl        M2  ✔ implemented — threshold ensemble → CND; σ_curve = SD(θ); CND misfit
#   nonequilibrium.jl  M3  ✔ implemented — driven cycles (R1/R2/R3); current; dissipation
#   asymmetry.jl       M3  ✔ implemented — P3 skew, Δskew, symmetry residual, asymmetry index
#   inference.jl       M4  ✔ implemented — Bayesian CND vs skew-CND (Turing) + WAIC comparison

using Unitful
using Distributions
using Random
using Statistics: mean, var, quantile
using LinearAlgebra: nullspace, dot
using Catalyst: @reaction_network, netstoichmat
using Turing: @model, NUTS, sample

# --- chemical-potential axis (M1) ---
export T_STANDARD, rtln10
export mu_from_logdose, logdose_from_mu
export mu_from_conc, logdose, conc_from_logdose
# --- CND model + fit (M1) ---
export cnd_response, cnd_response_mu, fit_cnd
export ec50_to_theta0, theta0_to_ec50
export sigmax_to_sigmatheta, sigmatheta_to_sigmax
# --- thermodynamically consistent kinetics (M2) ---
export switch_box_network, thermo_consistent_rates, equilibrium_constants
export reaction_cycles, wegscheider_residuals, detailed_balance_holds
# --- ensemble → CND emergence (M2) ---
export sample_thresholds, bulk_response, population_response
export ensemble_curve, curve_width, cnd_misfit
# --- nonequilibrium driven cycles (M3) ---
export twostate_response, twostate_shift, duty_fraction, twostate_current
export dissipation, entropy_production, ness
export threestate_response, threestate_current
export pushpull_response, pushpull_amplitude
# --- P3 asymmetry (M3) ---
export response_sensitivity, curve_skew, drive_skew_increment
export symmetry_residual, asymmetry_index
# --- Bayesian inference + model comparison (M4) ---
export skew_cnd_response, cnd_model, skew_cnd_model
export fit_bayesian, waic, compare_models

include("chempotential.jl")
include("cnd.jl")
include("kinetics.jl")
include("ensemble.jl")
include("nonequilibrium.jl")
include("asymmetry.jl")
include("inference.jl")

end # module ThermoDoseResponse
