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
#   nonequilibrium.jl  M3     PLACEHOLDER — ATP-driven cycles; entropy production
#   asymmetry.jl       M3     PLACEHOLDER — P3 nonequilibrium asymmetry index
#   inference.jl       M4     PLACEHOLDER — CND vs thermodynamic-threshold (Turing)

using Unitful
using Distributions
using Random
using Statistics: mean
using LinearAlgebra: nullspace, dot
using Catalyst: @reaction_network, netstoichmat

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

include("chempotential.jl")
include("cnd.jl")
include("kinetics.jl")
include("ensemble.jl")
include("nonequilibrium.jl")
include("asymmetry.jl")
include("inference.jl")

end # module ThermoDoseResponse
