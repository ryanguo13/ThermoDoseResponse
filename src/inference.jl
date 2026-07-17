# inference.jl — M4
# CND vs. thermodynamic-threshold model comparison (full Bayesian, Turing).
# Refs: CLAUDE.md §4 (M4), §5, §7 (Turing locked); docs/theory.md §3–§4;
#       docs/P3_nonequilibrium_derivation.md (drive-induced skew).
#
# Two competing generative models for a dose–response curve R(x), x = log-dose ≡ μ/RTln10:
#   • CND (symmetric, statistical baseline):  R = Φ((x − x★)/σ_x)                  (Eq. 3.4)
#   • skew-CND (thermodynamic / driven):      R = Φ( sinh( asinh((x − x★)/σ_x) − ε ) )
# The skew-CND is a sinh-arcsinh–warped normal CDF: monotone, closed-form, and it reduces
# EXACTLY to the CND at ε = 0. ε is the nonequilibrium skew handle — the drive-dependent
# asymmetry of P3 (R3/R4) shows up as ε ≠ 0. Model comparison (WAIC) then asks whether the
# data need the extra asymmetry parameter, i.e. whether the switch ensemble is driven.

"""
    skew_cnd_response(x; m, s, ε) -> R ∈ (0,1)

Sinh-arcsinh skewed CND: R = Φ( sinh( asinh((x−m)/s) − ε ) ). Monotone in x for s > 0,
and equals the symmetric [`cnd_response`](@ref) exactly when ε = 0. ε > 0 skews the curve.
"""
skew_cnd_response(x; m, s, ε) = cdf(Normal(), sinh(asinh((x - m) / s) - ε))

# ── Turing generative models ─────────────────────────────────────────────────────────
# Weakly-informative priors; homoscedastic Normal observation noise on the response.

@model function cnd_model(x, R)
    m ~ Normal(0, 10)
    s ~ truncated(Normal(0, 5); lower = 1e-2)
    σ ~ truncated(Normal(0, 0.3); lower = 1e-4)
    for i in eachindex(x)
        R[i] ~ Normal(cnd_response(x[i]; xmid = m, sigmax = s), σ)
    end
end

@model function skew_cnd_model(x, R)
    m ~ Normal(0, 10)
    s ~ truncated(Normal(0, 5); lower = 1e-2)
    ε ~ Normal(0, 1)                       # skew handle; 0 ⇒ symmetric CND
    σ ~ truncated(Normal(0, 0.3); lower = 1e-4)
    for i in eachindex(x)
        R[i] ~ Normal(skew_cnd_response(x[i]; m = m, s = s, ε = ε), σ)
    end
end

"""
    fit_bayesian(model; nsamples = 1000, nadapt = nsamples, rng = Random.default_rng()) -> Chains

Sample a Turing dose–response model with NUTS. `model` is a constructed model instance,
e.g. `cnd_model(x, R)` or `skew_cnd_model(x, R)`.
"""
function fit_bayesian(model; nsamples::Integer = 1000, nadapt::Integer = nsamples,
                      rng::AbstractRNG = Random.default_rng())
    return sample(rng, model, NUTS(nadapt, 0.8), nsamples; progress = false)
end

_logsumexp(v) = (m = maximum(v); m + log(sum(x -> exp(x - m), v)))

"""
    waic(P, σ, R) -> (; waic, elpd, p_waic, lppd)

Watanabe–Akaike information criterion from posterior predictive means. `P` is an
S×N matrix (S posterior samples × N observations) of predicted response means, `σ` the
length-S observation-noise samples, `R` the N observed responses. Lower WAIC ⇒ better
expected predictive fit. (Computed by hand to avoid extra deps; standard WAIC formula:
elpd = Σᵢ [logmeanₛ p(Rᵢ|θₛ) − varₛ log p(Rᵢ|θₛ)], WAIC = −2·elpd.)
"""
function waic(P::AbstractMatrix, σ::AbstractVector, R::AbstractVector)
    S, N = size(P)
    lppd = 0.0
    pwaic = 0.0
    for i in 1:N
        col = [logpdf(Normal(P[j, i], σ[j]), R[i]) for j in 1:S]
        lppd += _logsumexp(col) - log(S)
        pwaic += var(col)
    end
    return (; waic = -2 * (lppd - pwaic), elpd = lppd - pwaic, p_waic = pwaic, lppd)
end

_col(chain, sym) = vec(Array(chain[sym]))

"""
    compare_models(x, R; nsamples = 800, nadapt = nsamples, rng = Random.default_rng())

Fit the symmetric CND and the skew-CND (thermodynamic/driven) models to a dose–response
dataset and compare them. Returns a NamedTuple with each model's WAIC, the WAIC advantage
`Δwaic = waic_cnd − waic_skew` (>0 ⇒ the skewed model predicts better ⇒ evidence of
asymmetry/drive), the favored model, the posterior of the skew ε (its 2.5/50/97.5%
quantiles), and both chains. Also returns the CND midpoint/width posteriors (↔ θ₀, σ_θ via
the M1 axis maps) — the activation-free-energy parameters CLAUDE.md §4 asks for.
"""
function compare_models(x, R; nsamples::Integer = 800, nadapt::Integer = nsamples,
                        rng::AbstractRNG = Random.default_rng())
    chA = fit_bayesian(cnd_model(x, R); nsamples, nadapt, rng)
    chB = fit_bayesian(skew_cnd_model(x, R); nsamples, nadapt, rng)

    mA, sA, σA = _col(chA, :m), _col(chA, :s), _col(chA, :σ)
    PA = [cnd_response(x[i]; xmid = mA[j], sigmax = sA[j]) for j in eachindex(mA), i in eachindex(x)]
    wA = waic(PA, σA, R)

    mB, sB, εB, σB = _col(chB, :m), _col(chB, :s), _col(chB, :ε), _col(chB, :σ)
    PB = [skew_cnd_response(x[i]; m = mB[j], s = sB[j], ε = εB[j])
          for j in eachindex(mB), i in eachindex(x)]
    wB = waic(PB, σB, R)

    return (;
        waic_cnd = wA.waic, waic_skew = wB.waic,
        Δwaic = wA.waic - wB.waic,
        favored = wA.waic ≤ wB.waic ? :cnd : :skew,
        xmid = (mean = mean(mA), q = quantile(mA, (0.025, 0.5, 0.975))),
        sigmax = (mean = mean(sA), q = quantile(sA, (0.025, 0.5, 0.975))),
        eps = (mean = mean(εB), q = quantile(εB, (0.025, 0.5, 0.975))),
        chains = (; cnd = chA, skew = chB),
    )
end
