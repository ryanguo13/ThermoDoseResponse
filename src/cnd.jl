# cnd.jl — M1
# Cumulative-normal-distribution (CND) dose–response law + fitting.
# Refs: CLAUDE.md §2; docs/theory.md §3 (ensemble → CND, [exact given Gaussian p(θ)]).
#
# The dose–response curve is the CDF of the activation-free-energy distribution
# (Eq. 3.2). For Gaussian thresholds p(θ)=N(θ₀, σ_θ²):
#     R(μ)   = Φ((μ − θ₀)/σ_θ)                                      (Eq. 3.3)
#     R(x₁₀) = Φ((x₁₀ − x★)/σ_x),  x★=(θ₀−μ°)/(RT·ln10), σ_x=σ_θ/(RT·ln10)  (Eq. 3.4)
# Parameter reading: x★ ↔ mean activation free energy (↔ log₁₀ EC50, Eq. 3.5);
# σ_x ↔ threshold heterogeneity.

"""
    cnd_response(x10; xmid, sigmax) -> R ∈ (0,1)   [exact given Gaussian p(θ)]

CND dose–response in the log-dose coordinate: R = Φ((x₁₀ − x★)/σ_x)  (Eq. 3.4).
`xmid` is the curve midpoint x★ (= log₁₀ EC50), `sigmax` the width in decades (>0).
"""
cnd_response(x10; xmid, sigmax) = cdf(Normal(xmid, sigmax), x10)

"""
    cnd_response_mu(μ; θ0, σθ) -> R ∈ (0,1)   [exact given Gaussian p(θ)]

CND in the chemical-potential coordinate: R = Φ((μ − θ₀)/σ_θ)  (Eq. 3.3). Accepts
Unitful `μ, θ0, σθ` (energy·mol⁻¹); the standardized argument is dimensionless.
"""
cnd_response_mu(μ; θ0, σθ) = cdf(Normal(), _dimensionless((μ - θ0) / σθ))

"""
    fit_cnd(x10, R; weights = nothing) -> (; xmid, sigmax)   [M1 quick fit]

Recover the CND parameters (x★, σ_x) from dose–response points by **weighted probit linear
regression**: Φ⁻¹(R) = x₁₀/σ_x − x★/σ_x is linear in x₁₀, so a weighted least-squares line
gives σ_x = 1/slope and x★ = −intercept·σ_x. Deterministic and dependency-free. (Full
Bayesian fitting with uncertainty is deferred to M4, `inference.jl`.)

Default weights are variance-stabilizing, w = R(1−R): a fraction R has Bernoulli variance
∝ R(1−R), so saturated tail points (probit → ±∞, little information) are down-weighted.
This keeps the fit robust for non-Gaussian curves while, for an exact CND, leaving the
result unchanged — the points are collinear in probit space, so every weighting recovers
the same (x★, σ_x). Pass `weights` to override.

Responses must lie strictly in (0,1) for the probit; points at 0 or 1 are dropped.
"""
function fit_cnd(x10, R; weights = nothing)
    x = float.(collect(x10))
    r = float.(collect(R))
    length(x) == length(r) || throw(ArgumentError("x10 and R must have equal length"))
    mask = (r .> 0) .& (r .< 1)
    xs = x[mask]
    rs = r[mask]
    ys = quantile.(Normal(), rs)               # Φ⁻¹(R)
    length(xs) ≥ 2 || throw(ArgumentError("fit_cnd needs ≥2 responses strictly in (0,1)"))
    w = weights === nothing ? rs .* (1 .- rs) : float.(collect(weights))[mask]
    W = sum(w)
    x̄ = sum(w .* xs) / W
    ȳ = sum(w .* ys) / W
    Sxx = sum(w .* abs2.(xs .- x̄))
    Sxx > 0 || throw(ArgumentError("fit_cnd needs ≥2 distinct dose values"))
    slope = sum(w .* (xs .- x̄) .* (ys .- ȳ)) / Sxx
    intercept = ȳ - slope * x̄
    return (; xmid = -intercept / slope, sigmax = 1 / slope)
end

"""
    ec50_to_theta0(EC50; T = T_STANDARD, μ0, c0 = 1u"mol/L") -> θ₀   [exact]

Mean activation free energy from EC50 (Eq. 3.5):
    θ₀ = μ° + RT·ln10 · log₁₀(EC50/c°).
Equivalently `mu_from_logdose(log₁₀(EC50/c°))` — the classical EC50 is a mean threshold
free energy.
"""
ec50_to_theta0(EC50; T = T_STANDARD, μ0, c0 = 1u"mol/L") =
    mu_from_logdose(logdose(EC50; c0 = c0); T = T, μ0 = μ0)

"""
    theta0_to_ec50(θ0; T = T_STANDARD, μ0, c0 = 1u"mol/L") -> EC50   [exact]

Inverse of [`ec50_to_theta0`](@ref): EC50 = c° · 10^((θ₀ − μ°)/(RT·ln10)).
"""
theta0_to_ec50(θ0; T = T_STANDARD, μ0, c0 = 1u"mol/L") =
    conc_from_logdose(logdose_from_mu(θ0; T = T, μ0 = μ0); c0 = c0)

"""
    sigmax_to_sigmatheta(sigmax; T = T_STANDARD) -> σ_θ   [exact]

Convert a curve width (decades) to a threshold-distribution SD (energy): σ_θ = σ_x·RT·ln10.
This is prediction P1's bridge: σ_θ = SD of single-cell activation free energies (docs/theory.md §4).
"""
sigmax_to_sigmatheta(sigmax; T = T_STANDARD) = sigmax * rtln10(T)

"""
    sigmatheta_to_sigmax(σθ; T = T_STANDARD) -> σ_x   [exact]

Inverse: σ_x = σ_θ/(RT·ln10), the curve width in decades. Returns a dimensionless number.
"""
sigmatheta_to_sigmax(σθ; T = T_STANDARD) = _dimensionless(σθ / rtln10(T))
