using Test
using ThermoDoseResponse
using Unitful
using Distributions
using Statistics: std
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

end
