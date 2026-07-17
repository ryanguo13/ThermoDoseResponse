# experiments/02_recovery_P1 — M4 (prediction P1): synthetic recovery
# Single-cell activation-free-energy thresholds → predict the bulk dose–response curve with
# NO free parameters, and recover σ_curve = SD(θ) by Bayesian fit (posterior brackets the
# single-cell SD). SYNTHETIC proof-of-concept — definitive P1 needs collaborator FRET data
# (future work). Refs: CLAUDE.md §2 (P1), §8; docs/theory.md §4 (P1); data/data_README.md §D.
#
# ALL DATA IS SIMULATED (CLAUDE.md §8). Reproducible: single script, fixed RNG seed.
#   julia --project=. experiments/02_recovery_P1/run.jl

using ThermoDoseResponse
using Distributions
using Random
using Statistics: mean, std, quantile

const SEED = 20260717
const HERE = @__DIR__
const OUT = joinpath(HERE, "results")
mkpath(OUT)

function writecsv(path, header::Vector{String}, cols...)
    open(path, "w") do io
        println(io, join(header, ","))
        for i in 1:length(cols[1])
            println(io, join((col[i] for col in cols), ","))
        end
    end
end

function main()
    println("experiment 02 — P1 recovery (SIMULATED). seed = ", SEED)
    rng = MersenneTwister(SEED)
    θ0, σθ, ncells = -6.5, 0.8, 400

    # (1) "single-cell measurement": a sample of thresholds and their directly-measured SD.
    θ = rand(rng, Normal(θ0, σθ), ncells)
    mean_single, sd_single = mean(θ), std(θ)
    writecsv(joinpath(OUT, "thresholds.csv"), ["theta"], θ)

    # (2) measured bulk curve: activated fraction of a large population + measurement noise.
    x = collect(-9.5:0.25:-3.5)
    Rclean = bulk_response(rand(rng, Normal(θ0, σθ), 20_000), x)
    Rnoisy = clamp.(Rclean .+ 0.02 .* randn(rng, length(x)), 1e-4, 1 - 1e-4)
    # PARAMETER-FREE prediction from the single-cell mean & SD (no curve fitting) — this is P1.
    Rpred = cnd_response.(x; xmid = mean_single, sigmax = sd_single)
    writecsv(joinpath(OUT, "bulk_curve.csv"),
             ["x", "R_measured", "R_pred_singlecell"], x, Rnoisy, Rpred)

    # (3) Bayesian recovery of σ_curve from the bulk data alone; its posterior should bracket SD(θ).
    ch = fit_bayesian(cnd_model(x, Rnoisy); nsamples = 1000, nadapt = 1000,
                      rng = MersenneTwister(SEED + 1))
    s_post = vec(Array(ch[:s]))
    writecsv(joinpath(OUT, "sigma_posterior.csv"), ["sigma_curve"], s_post)

    q = quantile(s_post, (0.025, 0.5, 0.975))
    println("  single-cell SD(θ)         = ", round(sd_single, digits = 3))
    println("  bulk σ_curve posterior    = ", round(mean(s_post), digits = 3),
            "  95% CI [", round(q[1], digits = 3), ", ", round(q[3], digits = 3), "]")
    println("  P1 holds: SD(θ) inside σ_curve 95% CI? ",
            q[1] ≤ sd_single ≤ q[3])
    open(joinpath(OUT, "summary.txt"), "w") do io
        println(io, "SIMULATED  seed=$SEED  θ0=$θ0  σθ=$σθ  ncells=$ncells")
        println(io, "SD(theta)=$sd_single  sigma_curve_mean=$(mean(s_post))  CI95=[$(q[1]),$(q[3])]")
    end
    println("results → ", OUT)
end

main()
