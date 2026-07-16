# ensemble.jl — M2 (foundational figure)
# Populations of switches; threshold distributions → CND; σ_curve = SD(θ); when CND fails.
# Refs: CLAUDE.md §2, §4 (M2 foundational figure); docs/theory.md §3, §5 (assumptions A2, A4).
#
# Each responder is a hard threshold switch, ON ⇔ μ ≥ θ (Eq. 3.1). The bulk (graded)
# response is the activated fraction R(μ) = P(θ ≤ μ) = F_θ(μ) (Eq. 3.2) — the CDF of the
# threshold distribution. Gaussian p(θ) ⇒ CND; this module also measures WHEN the CND
# holds vs. fails (Gaussian vs. skewed vs. bimodal thresholds; A4).

"""
    sample_thresholds(dist, n; rng = Random.default_rng()) -> Vector

Draw `n` activation-free-energy thresholds θ from a univariate distribution `dist`
(any Distributions.jl distribution). Each θ is one responder's switch threshold (§3.1).
"""
sample_thresholds(dist, n::Integer; rng::AbstractRNG = Random.default_rng()) =
    rand(rng, dist, n)

"""
    bulk_response(θ, μ) -> R ∈ [0,1]   [exact, hard-threshold ensemble]

Activated fraction of a finite hard-threshold ensemble at potential μ:
R(μ) = mean(θ .≤ μ), the empirical CDF of the thresholds (Eq. 3.1–3.2). `θ` is a vector
of thresholds; `μ` a scalar or vector query on the same scale as θ.
"""
bulk_response(θ::AbstractVector, μ::Number) = count(<=(μ), θ) / length(θ)
bulk_response(θ::AbstractVector, μ::AbstractVector) = [bulk_response(θ, m) for m in μ]

"""
    population_response(dist, μ) -> R ∈ [0,1]   [exact, n→∞ limit]

Infinite-ensemble bulk response R(μ) = cdf(dist, μ) (Eq. 3.2). For `dist = Normal` this
is exactly the CND; any departure of `dist` from Normal is a departure from the CND (A4).
"""
population_response(dist, μ::Number) = cdf(dist, μ)
population_response(dist, μ::AbstractVector) = cdf.(dist, μ)

"""
    ensemble_curve(dist, μgrid, n; rng = Random.default_rng()) -> (; μ, R, θ)

Simulate a finite ensemble: draw `n` thresholds from `dist`, evaluate the bulk curve on
`μgrid`, and return the grid, the curve, and the sampled thresholds (so callers can compare
the fitted σ_curve against SD(θ) directly).
"""
function ensemble_curve(dist, μgrid, n::Integer; rng::AbstractRNG = Random.default_rng())
    θ = sample_thresholds(dist, n; rng = rng)
    g = collect(μgrid)
    return (; μ = g, R = bulk_response(θ, g), θ = θ)
end

"""
    curve_width(μgrid, R) -> σ_curve

Width (SD, in the units of `μgrid`) of the CND best-fitting a bulk curve, via [`fit_cnd`](@ref).
The emergence claim (prediction P1): for a Gaussian ensemble σ_curve == SD(θ), parameter-free
after axis calibration (docs/theory.md §4).
"""
curve_width(μgrid, R) = fit_cnd(μgrid, R).sigmax

"""
    cnd_misfit(μgrid, R) -> (; xmid, sigmax, max_resid, rmse)

Fit a CND to a bulk curve and report the residual magnitude — a scalar measure of how well
the *symmetric* CND describes the ensemble. ≈0 when thresholds are Gaussian (A4 holds);
grows for skewed / bimodal thresholds. This is the "when does the CND hold vs. fail" map
that experiment 01 draws (docs/theory.md §5, assumption A4; CLAUDE.md §4).
"""
function cnd_misfit(μgrid, R)
    f = fit_cnd(μgrid, R)
    g = collect(μgrid)
    Rhat = cnd_response.(g; xmid = f.xmid, sigmax = f.sigmax)
    resid = collect(R) .- Rhat
    return (; f.xmid, f.sigmax,
            max_resid = maximum(abs, resid),
            rmse = sqrt(mean(abs2, resid)))
end
