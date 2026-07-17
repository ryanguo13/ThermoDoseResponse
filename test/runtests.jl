using Test
using ThermoDoseResponse
using Unitful
using Distributions
using Statistics: std, mean, quantile
using Random: MersenneTwister

# M1 implements the axis identity + CND core; M2 the Wegscheider/Haldane invariant and the
# ensemble → CND emergence. All are real tests below.
# Run with:  julia --project=. -e 'using Pkg; Pkg.test()'

@testset "ThermoDoseResponse" begin

    @testset "axis identity (M1)" begin
        # docs/theory.md §2, Eq. 2.2 — [exact].
        T = 298.15u"K"
        μ0 = -12.3u"kJ/mol"

        # μ ↔ x₁₀ round-trips to machine precision, across doses spanning many decades.
        for x in (-9.0, -6.0, -3.0, 0.0, 2.5, 7.0)
            μ = mu_from_logdose(x; T = T, μ0 = μ0)
            @test logdose_from_mu(μ; T = T, μ0 = μ0) ≈ x atol = 1e-12
        end

        # Round-trip must hold even when μ0 and the RT·ln10 slope are in *different*
        # energy units — guards against the "strip without convert" units bug.
        μ0J = -12300.0u"J/mol"
        @test logdose_from_mu(mu_from_logdose(4.0; μ0 = μ0J); μ0 = μ0J) ≈ 4.0 atol = 1e-12

        # RT·ln10 ≈ 5.7076 kJ/mol per decade at 298.15 K, and the factor is unit-carrying.
        @test ustrip(u"kJ/mol", rtln10(298.15u"K")) ≈ 5.7076 atol = 1e-3
        @test dimension(rtln10(T)) == dimension(u"kJ/mol")

        # Concentration path agrees with the log-dose path (Eq. 2.1 ⇔ 2.2).
        c = 1e-6u"mol/L"
        @test logdose(c) ≈ -6.0 atol = 1e-12
        @test mu_from_conc(c; T = T, μ0 = μ0) ≈ mu_from_logdose(-6.0; T = T, μ0 = μ0)
    end

    @testset "CND round-trip (M1)" begin
        # docs/theory.md §3, Eq. 3.3–3.5.
        xmid_true = -6.3
        sigmax_true = 0.8
        x10 = collect(-10.0:0.25:-2.0)
        R = cnd_response.(x10; xmid = xmid_true, sigmax = sigmax_true)

        # Fitting recovers the generating parameters (noiseless ⇒ near-exact).
        fit = fit_cnd(x10, R)
        @test fit.xmid ≈ xmid_true atol = 1e-8
        @test fit.sigmax ≈ sigmax_true atol = 1e-8

        # R is a proper CDF: monotone increasing, midpoint at R = ½.
        @test issorted(R)
        @test cnd_response(xmid_true; xmid = xmid_true, sigmax = sigmax_true) ≈ 0.5

        # μ-coordinate and x-coordinate CNDs agree under the axis map.
        T = 298.15u"K"; μ0 = -12.3u"kJ/mol"
        θ0 = mu_from_logdose(xmid_true; T = T, μ0 = μ0)
        σθ = sigmax_to_sigmatheta(sigmax_true; T = T)
        μtest = mu_from_logdose(-5.0; T = T, μ0 = μ0)
        @test cnd_response_mu(μtest; θ0 = θ0, σθ = σθ) ≈
              cnd_response(-5.0; xmid = xmid_true, sigmax = sigmax_true)

        # EC50 ↔ θ₀ round-trip (Eq. 3.5).
        EC50 = 5e-7u"mol/L"
        θ0e = ec50_to_theta0(EC50; T = T, μ0 = μ0)
        @test theta0_to_ec50(θ0e; T = T, μ0 = μ0) ≈ EC50 rtol = 1e-10
        @test cnd_response_mu(θ0e; θ0 = θ0e, σθ = σθ) ≈ 0.5

        # Width mapping σ_x ↔ σ_θ round-trips.
        @test sigmatheta_to_sigmax(sigmax_to_sigmatheta(0.7; T = T); T = T) ≈ 0.7 rtol = 1e-12
    end

    @testset "Wegscheider/Haldane consistency (M2)" begin
        # CLAUDE.md §6 — non-negotiable, tested invariant. docs/theory.md §3.1.
        rn = switch_box_network()

        # Rates built from a free-energy landscape satisfy detailed balance.
        g = (0.0, 1.5, -0.8, 0.3)          # state free energies (RT units)
        rates = thermo_consistent_rates(g)
        @test detailed_balance_holds(rn, rates.kf, rates.kr)
        @test maximum(abs, wegscheider_residuals(rn, rates.kf, rates.kr)) < 1e-10

        # Haldane: K = kf/kr equals exp(-Δg) reaction-by-reaction.
        Δg = [g[2] - g[1], g[4] - g[3], g[3] - g[1], g[4] - g[2]]
        @test equilibrium_constants(rates.kf, rates.kr) ≈ exp.(-Δg)

        # Perturbing ONE rate constant off-balance MUST break it (fail loudly).
        kf_bad = copy(rates.kf); kf_bad[1] *= 2.0
        @test !detailed_balance_holds(rn, kf_bad, rates.kr)
        @test maximum(abs, wegscheider_residuals(rn, kf_bad, rates.kr)) > 1e-6

        # The box has exactly one cycle (one Wegscheider constraint).
        @test size(reaction_cycles(rn), 2) == 1
    end

    @testset "ensemble → CND emergence (M2)" begin
        # docs/theory.md §3–§5; CLAUDE.md §4 (foundational figure).
        rng = MersenneTwister(20260717)
        θ0 = -6.5; σθ = 0.9
        dist = Normal(θ0, σθ)
        μgrid = collect(-11.0:0.2:-2.0)

        # Finite Gaussian-threshold ensemble ⇒ CND with σ_curve = SD(θ) (emergence claim, P1).
        ec = ensemble_curve(dist, μgrid, 200_000; rng = rng)
        σ_curve = curve_width(ec.μ, ec.R)
        @test σ_curve ≈ std(ec.θ) rtol = 0.05
        @test σ_curve ≈ σθ rtol = 0.05
        @test fit_cnd(ec.μ, ec.R).xmid ≈ θ0 atol = 0.05

        # Population limit is an *exact* CND for Gaussian thresholds → vanishing misfit.
        gaussian_misfit = cnd_misfit(μgrid, population_response(dist, μgrid))
        @test gaussian_misfit.max_resid < 1e-6
        @test gaussian_misfit.sigmax ≈ σθ rtol = 1e-3

        # A bimodal threshold distribution departs from the CND (A4 fails) → large misfit.
        bimodal = MixtureModel([Normal(-8.0, 0.4), Normal(-5.0, 0.4)], [0.5, 0.5])
        bimodal_misfit = cnd_misfit(μgrid, population_response(bimodal, μgrid))
        @test bimodal_misfit.max_resid > 0.02
        @test bimodal_misfit.max_resid > 100 * gaussian_misfit.max_resid
    end

    @testset "nonequilibrium driven cycles (M3)" begin
        # docs/P3_nonequilibrium_derivation.md (R1–R4).
        ωK, ωP, β = 1.0, 0.5, 1.0
        χ = duty_fraction(ωK, ωP)
        @test χ ≈ 2 / 3

        # R1 [exact]: the two-state driven switch is a SHIFTED LOGISTIC — no skew.
        for A in (0.0, 0.7, 1.6)
            us = twostate_shift(A; ωK = ωK, ωP = ωP, β = β)
            for x in (0.4, 1.1, 2.7)                    # reflection symmetry about the midpoint
                @test twostate_response(us + x; A = A, ωK = ωK, ωP = ωP, β = β) +
                      twostate_response(us - x; A = A, ωK = ωK, ωP = ωP, β = β) ≈ 1 atol = 1e-12
            end
            for u in (-2.0, 0.5, 3.0)                   # matches the closed form
                @test twostate_response(u; A = A, ωK = ωK, ωP = ωP, β = β) ≈
                      1 / (1 + exp(-(u - us))) atol = 1e-13
            end
        end
        # R1a: threshold shift slope dθ_eff/dA|₀ = −χ, and u*(A>0) ≤ 0.
        h = 1e-6
        @test (twostate_shift(h; ωK = ωK, ωP = ωP, β = β) -
               twostate_shift(-h; ωK = ωK, ωP = ωP, β = β)) / (2h) ≈ -χ atol = 1e-6
        @test twostate_shift(1.0; ωK = ωK, ωP = ωP, β = β) < 0

        # R1b/R1′: no current at equilibrium; dissipation Φ ∝ A² near equilibrium.
        @test twostate_current(0.5; A = 0.0, ωK = ωK, ωP = ωP, β = β) ≈ 0 atol = 1e-14
        Φ(A) = dissipation(twostate_current(0.3; A = A, ωK = ωK, ωP = ωP, β = β), A)
        @test Φ(0.01) / 0.01^2 ≈ Φ(0.02) / 0.02^2 rtol = 2e-2

        # ness: two-state generator (rates a:1→2, b:2→1) → π = [b, a]/(a+b).
        a, b = 2.0, 3.0
        @test ness([-a b; a -b]) ≈ [b, a] ./ (a + b)

        # R2 [verified]: covalent push–pull has NO dose–response at A = 0; low-dose response ∝ (e^{βA}−1).
        for u in (-3.0, 0.0, 2.0, 5.0)
            @test pushpull_response(u; A = 0.0, ωK = ωK, ωP = ωP, β = β) == 0.0
        end
        ratio(A) = pushpull_response(0.0; A = A, ωK = ωK, ωP = ωP, β = β) / (exp(β * A) - 1)
        @test ratio(0.001) ≈ ωK / ωP rtol = 1e-2         # small-drive limit
        @test pushpull_amplitude(0.5; ωK = ωK, ωP = ωP, β = β) >
              pushpull_amplitude(0.1; ωK = ωK, ωP = ωP, β = β) > 0   # turns on with drive

        # R3 [verified]: three-state cycle — structural skew at A=0; Δskew linear near equilibrium.
        k = (k12 = 1.0, k23 = 0.5, k31 = 2.0)
        ug = collect(-8:0.04:8)
        skew(A) = curve_skew(ug, [threestate_response(u; A = A, k...) for u in ug])
        @test threestate_current(0.5; A = 0.0, k...) ≈ 0 atol = 1e-12   # detailed balance at A=0
        @test abs(skew(0.0)) > 1e-3                                     # structural skew present
        Δ1 = skew(0.01) - skew(0.0)
        Δ2 = skew(0.02) - skew(0.0)
        @test Δ2 ≈ 2Δ1 rtol = 0.1                                       # Δskew ∝ A near equilibrium
    end

    @testset "P3 asymmetry (M3)" begin
        ug = collect(-8:0.04:8)
        # A symmetric CND has ~zero skew, symmetry residual, and asymmetry index.
        Rc = cnd_response.(ug; xmid = 0.3, sigmax = 1.2)
        @test abs(curve_skew(ug, Rc)) < 1e-6
        _, S = symmetry_residual(ug, Rc; center = 0.3)
        @test maximum(abs, S) < 1e-6
        @test asymmetry_index(ug, Rc) < 1e-6

        # A driven three-state curve breaks symmetry → positive asymmetry index.
        k = (k12 = 1.0, k23 = 0.5, k31 = 2.0)
        Rd = [threestate_response(u; A = 0.5, k...) for u in ug]
        @test asymmetry_index(ug, Rd) > 1e-2
        @test asymmetry_index(ug, Rd) > 100 * asymmetry_index(ug, Rc)

        # drive_skew_increment isolates the nonequilibrium part.
        s0 = curve_skew(ug, [threestate_response(u; A = 0.0, k...) for u in ug])
        sA = curve_skew(ug, Rd)
        @test drive_skew_increment(sA, s0) ≈ sA - s0
        @test drive_skew_increment(sA, s0) > 0
    end

    @testset "Bayesian inference (M4)" begin
        # docs/theory.md §3–§4; the skew-CND is the driven/thermodynamic model (P3 skew).

        # skew-CND reduces EXACTLY to the symmetric CND at ε = 0.
        for x in (-2.3, 0.0, 1.7)
            @test skew_cnd_response(x; m = 0.4, s = 1.1, ε = 0.0) ≈
                  cnd_response(x; xmid = 0.4, sigmax = 1.1) atol = 1e-12
        end

        # Monotone, in (0,1); ε > 0 is detectably asymmetric, ε = 0 is not.
        xg = collect(-6.0:0.1:6.0)
        Rskew = skew_cnd_response.(xg; m = 0.0, s = 1.0, ε = 0.8)
        @test issorted(Rskew)
        @test all(0 .< Rskew .< 1)
        @test asymmetry_index(xg, Rskew) > 1e-2
        @test asymmetry_index(xg, skew_cnd_response.(xg; m = 0.0, s = 1.0, ε = 0.0)) < 1e-6

        # WAIC prefers predictions that fit better (deterministic).
        Rt = cnd_response.(xg; xmid = 0.0, sigmax = 1.0)
        S, N = 25, length(xg)
        Pgood = [Rt[i] for _ in 1:S, i in 1:N]
        Pbad = [0.5 for _ in 1:S, i in 1:N]
        σs = fill(0.05, S)
        @test waic(Pgood, σs, Rt).waic < waic(Pbad, σs, Rt).waic

        # Bayesian fit: symmetric CND data ⇒ (x★, σ_x) recovered and ε posterior brackets 0.
        rng = MersenneTwister(7)
        x = collect(-4.0:0.4:4.0)
        Rsym = clamp.(cnd_response.(x; xmid = 0.6, sigmax = 1.3) .+ 0.01 .* randn(rng, length(x)),
                      1e-4, 1 - 1e-4)
        cmp = compare_models(x, Rsym; nsamples = 250, nadapt = 250, rng = MersenneTwister(11))
        @test isapprox(cmp.xmid.mean, 0.6; atol = 0.25)
        @test isapprox(cmp.sigmax.mean, 1.3; atol = 0.4)
        @test abs(cmp.eps.mean) < 0.5

        # Bayesian fit: strongly skewed data ⇒ ε posterior clearly away from 0 (drive detected).
        Rskd = clamp.(skew_cnd_response.(x; m = 0.0, s = 1.0, ε = 0.9) .+ 0.01 .* randn(rng, length(x)),
                      1e-4, 1 - 1e-4)
        chS = fit_bayesian(skew_cnd_model(x, Rskd); nsamples = 250, nadapt = 250,
                           rng = MersenneTwister(13))
        @test mean(vec(Array(chS[:ε]))) > 0.3
    end

end
