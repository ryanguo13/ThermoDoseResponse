#!/usr/bin/env julia
# script/quickcheck.jl — fast sanity demo of the vital ThermoDoseResponse functions.
# Usage:  julia --project=. script/quickcheck.jl [m1|m2|all]
# Prints the key physical numbers and checks the core invariants WITHOUT the full test
# suite. Exit code 0 iff every check passes.

using ThermoDoseResponse
using Unitful
using Distributions
using Statistics: std
using Random: MersenneTwister

const PASS = Ref(0)
const FAIL = Ref(0)
function check(name, cond)
    if cond
        PASS[] += 1
        println("  ✓ ", name)
    else
        FAIL[] += 1
        println("  ✗ ", name, "   <-- FAILED")
    end
end
kJ(x) = round(ustrip(u"kJ/mol", x), digits = 3)   # kJ/mol as a plain number

function m1()
    println("── M1: chemical-potential axis + CND ──")
    T = 310.15u"K"; μ0 = -20.0u"kJ/mol"
    println("  RT·ln10 @310.15K   = ", kJ(rtln10(T)), " kJ/mol per decade")

    x = 3.7
    xrt = logdose_from_mu(mu_from_logdose(x; T = T, μ0 = μ0); T = T, μ0 = μ0)
    check("axis round-trip μ↔x (machine precision)", isapprox(xrt, x; atol = 1e-12))

    EC50 = 1e-9u"mol/L"
    θ0 = ec50_to_theta0(EC50; T = T, μ0 = μ0)
    println("  EC50 = 1 nM        -> θ₀ = ", kJ(θ0), " kJ/mol")
    check("EC50 ↔ θ₀ round-trip", isapprox(theta0_to_ec50(θ0; T = T, μ0 = μ0), EC50; rtol = 1e-10))

    xmid, sig = -6.3, 0.8
    xs = collect(-10:0.25:-2)
    R = cnd_response.(xs; xmid = xmid, sigmax = sig)
    f = fit_cnd(xs, R)
    check("CND fit recovers (x★, σ_x)",
          isapprox(f.xmid, xmid; atol = 1e-8) && isapprox(f.sigmax, sig; atol = 1e-8))
    check("R at midpoint = ½", isapprox(cnd_response(xmid; xmid = xmid, sigmax = sig), 0.5))
end

function m2()
    println("── M2: detailed balance + ensemble → CND ──")
    rn = switch_box_network()
    g = (0.0, 1.5, -0.8, 0.3)                       # state free energies (RT units)
    r = thermo_consistent_rates(g)
    res = maximum(abs, wegscheider_residuals(rn, r.kf, r.kr))
    println("  Wegscheider residual (consistent) = ", round(res, sigdigits = 3))
    check("detailed balance holds for consistent rates", detailed_balance_holds(rn, r.kf, r.kr))

    kf_bad = copy(r.kf); kf_bad[1] *= 2
    resb = maximum(abs, wegscheider_residuals(rn, kf_bad, r.kr))
    println("  Wegscheider residual (perturbed)  = ", round(resb, sigdigits = 3))
    check("perturbed rates fail loudly", !detailed_balance_holds(rn, kf_bad, r.kr))

    rng = MersenneTwister(20260717)
    θ0, σθ = -6.5, 0.9
    ec = ensemble_curve(Normal(θ0, σθ), collect(-11:0.2:-2), 200_000; rng = rng)
    σc = curve_width(ec.μ, ec.R)
    println("  σ_curve = ", round(σc, digits = 4),
            "   SD(θ) = ", round(std(ec.θ), digits = 4), "   (target σθ = ", σθ, ")")
    check("σ_curve ≈ SD(θ) (emergence, P1)", isapprox(σc, std(ec.θ); rtol = 0.05))

    gm = cnd_misfit(ec.μ, population_response(Normal(θ0, σθ), ec.μ)).max_resid
    bm = cnd_misfit(ec.μ, population_response(MixtureModel([Normal(-8, 0.4), Normal(-5, 0.4)]), ec.μ)).max_resid
    println("  CND max-residual:  Gaussian = ", round(gm, sigdigits = 2),
            "   bimodal = ", round(bm, sigdigits = 2))
    check("bimodal thresholds depart from CND (A4 fails)", bm > 0.02 && bm > 100gm)
end

function m3()
    println("── M3: nonequilibrium drive (P3) ──")
    ωK, ωP, β = 1.0, 0.4, 1.0
    us = twostate_shift(1.0; ωK = ωK, ωP = ωP, β = β)
    refl = twostate_response(us + 1.3; A = 1.0, ωK = ωK, ωP = ωP, β = β) +
           twostate_response(us - 1.3; A = 1.0, ωK = ωK, ωP = ωP, β = β)
    check("R1 two-state: shifted logistic, no skew", isapprox(refl, 1.0; atol = 1e-12))

    Φ(A) = dissipation(twostate_current(0.3; A = A, ωK = ωK, ωP = ωP, β = β), A)
    println("  Φ/A²:  A=0.01 → ", round(Φ(0.01) / 0.01^2, sigdigits = 3),
            "   A=0.02 → ", round(Φ(0.02) / 0.02^2, sigdigits = 3))
    check("R1′ dissipation ∝ A² near equilibrium", isapprox(Φ(0.01) / 0.01^2, Φ(0.02) / 0.02^2; rtol = 2e-2))

    check("R2 covalent: no dose-response at A=0",
          pushpull_response(2.0; A = 0.0, ωK = ωK, ωP = ωP, β = β) == 0.0)

    k = (k12 = 1.0, k23 = 0.5, k31 = 2.0)
    ug = collect(-8:0.04:8)
    skew(A) = curve_skew(ug, [threestate_response(u; A = A, k...) for u in ug])
    s0 = skew(0.0)
    d1 = skew(0.01) - s0; d2 = skew(0.02) - s0
    println("  Δskew(0.02)/Δskew(0.01) = ", round(d2 / d1, sigdigits = 3), "  (→ 2 near eq.)")
    check("R3 three-state: Δskew ∝ A near equilibrium", isapprox(d2, 2d1; rtol = 0.1))

    Rc = cnd_response.(ug; xmid = 0.0, sigmax = 1.2)
    Rd = [threestate_response(u; A = 0.5, k...) for u in ug]
    ai_c, ai_d = asymmetry_index(ug, Rc), asymmetry_index(ug, Rd)
    println("  asymmetry index:  CND = ", round(ai_c, sigdigits = 2), "   driven = ", round(ai_d, sigdigits = 2))
    check("P3 asymmetry index: driven ≫ CND", ai_d > 1e-2 && ai_c < 1e-6)
end

function m4()
    println("── M4: Bayesian inference (CND vs skew-CND) ──")
    check("skew-CND reduces to CND at ε=0",
          isapprox(skew_cnd_response(1.3; m = 0.4, s = 1.1, ε = 0.0),
                   cnd_response(1.3; xmid = 0.4, sigmax = 1.1); atol = 1e-12))
    xg = collect(-6.0:0.1:6.0)
    ai0 = asymmetry_index(xg, skew_cnd_response.(xg; m = 0.0, s = 1.0, ε = 0.0))
    ai1 = asymmetry_index(xg, skew_cnd_response.(xg; m = 0.0, s = 1.0, ε = 0.8))
    println("  asymmetry index:  ε=0 → ", round(ai0, sigdigits = 2),
            "   ε=0.8 → ", round(ai1, sigdigits = 2))
    check("skew ε>0 flagged by asymmetry index", ai1 > 1e-2 && ai0 < 1e-6)
    Rt = cnd_response.(xg; xmid = 0.0, sigmax = 1.0)
    S, N = 20, length(xg)
    wg = waic([Rt[i] for _ in 1:S, i in 1:N], fill(0.05, S), Rt).waic
    wb = waic([0.5 for _ in 1:S, i in 1:N], fill(0.05, S), Rt).waic
    println("  WAIC:  good fit = ", round(wg, sigdigits = 3), "   bad fit = ", round(wb, sigdigits = 3))
    check("WAIC prefers better fit", wg < wb)
    println("  (full Bayesian MCMC fit is exercised in the test suite + experiment 02)")
end

sel = isempty(ARGS) ? "all" : lowercase(ARGS[1])
sel in ("m1", "all") && m1()
sel in ("m2", "all") && m2()
sel in ("m3", "all") && m3()
sel in ("m4", "all") && m4()
println()
if FAIL[] == 0
    println("ALL ", PASS[], " CHECKS PASSED ✓")
else
    println(FAIL[], " / ", PASS[] + FAIL[], " CHECKS FAILED ✗")
end
exit(FAIL[] == 0 ? 0 : 1)
