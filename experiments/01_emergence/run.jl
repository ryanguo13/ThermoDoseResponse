# experiments/01_emergence — M2 (foundational figure): data generation
# Ensemble of switches → CND, σ_curve = SD(θ), and the map of when the CND holds vs. fails
# (Gaussian / skewed / bimodal thresholds). Refs: CLAUDE.md §4 (M2); docs/theory.md §3, §5.
#
# ALL DATA HERE IS SIMULATED (CLAUDE.md §8 golden rule). This script writes tidy result
# tables into ./results/; the figure is rendered separately by ./plot.py (uv Python env).
# Reproducible: single script, fixed RNG seed.
#
#   julia --project=. experiments/01_emergence/run.jl

using ThermoDoseResponse
using Distributions
using Random
using Statistics: mean, std

const SEED = 20260717
const HERE = @__DIR__
const OUT = joinpath(HERE, "results")
mkpath(OUT)

# minimal dependency-free CSV writer (equal-length columns)
function writecsv(path, header::Vector{String}, cols...)
    open(path, "w") do io
        println(io, join(header, ","))
        for i in 1:length(cols[1])
            println(io, join((col[i] for col in cols), ","))
        end
    end
end

# ── Panel A: emergence — one finite Gaussian ensemble → CND ──────────────────────────
function panel_emergence()
    rng = MersenneTwister(SEED)
    θ0, σθ, n = -6.5, 0.9, 5_000
    μgrid = collect(-10.0:0.1:-3.0)
    ec = ensemble_curve(Normal(θ0, σθ), μgrid, n; rng = rng)
    f = fit_cnd(ec.μ, ec.R)
    Rfit = cnd_response.(ec.μ; xmid = f.xmid, sigmax = f.sigmax)
    writecsv(joinpath(OUT, "A_emergence_curve.csv"),
             ["mu", "R_ensemble", "R_cndfit"], ec.μ, ec.R, Rfit)
    writecsv(joinpath(OUT, "A_thresholds.csv"), ["theta"], ec.θ)
    return (; θ0, σθ, n, f.xmid, f.sigmax)
end

# ── Panel B: σ_curve = SD(θ) recovery over a sweep (prediction P1) ───────────────────
function panel_sigma_recovery()
    rng = MersenneTwister(SEED + 1)
    σθs = collect(0.3:0.1:1.6)
    n, reps = 20_000, 8
    μgrid = collect(-15.0:0.1:2.0)
    st, mcurve, scurve = Float64[], Float64[], Float64[]
    for σ in σθs
        widths = Float64[]
        for _ in 1:reps
            ec = ensemble_curve(Normal(-6.5, σ), μgrid, n; rng = rng)
            push!(widths, curve_width(ec.μ, ec.R))
        end
        push!(st, σ); push!(mcurve, mean(widths)); push!(scurve, std(widths))
    end
    writecsv(joinpath(OUT, "B_sigma_recovery.csv"),
             ["sigma_theta", "sigma_curve_mean", "sigma_curve_sd"], st, mcurve, scurve)
end

# ── Panel C: when the CND holds vs. fails (Gaussian / skewed / bimodal thresholds) ───
function panel_cnd_map()
    μgrid = collect(-12.0:0.05:-1.0)
    dists = [
        ("gaussian", Normal(-6.5, 0.9)),
        ("skewed",   Gumbel(-6.9, 0.7)),   # right-skewed; mean ≈ -6.5, SD ≈ 0.9, analytic cdf
        ("bimodal",  MixtureModel([Normal(-8.0, 0.5), Normal(-5.0, 0.5)], [0.5, 0.5])),
    ]
    names, maxres, rmses = String[], Float64[], Float64[]
    for (name, d) in dists
        Rpop = population_response(d, μgrid)
        f = fit_cnd(μgrid, Rpop)
        Rfit = cnd_response.(μgrid; xmid = f.xmid, sigmax = f.sigmax)
        writecsv(joinpath(OUT, "C_$(name).csv"),
                 ["mu", "R_pop", "R_cndfit", "resid"], μgrid, Rpop, Rfit, Rpop .- Rfit)
        m = cnd_misfit(μgrid, Rpop)
        push!(names, name); push!(maxres, m.max_resid); push!(rmses, m.rmse)
    end
    writecsv(joinpath(OUT, "C_misfit_summary.csv"), ["dist", "max_resid", "rmse"],
             names, maxres, rmses)
    return names .=> maxres
end

function main()
    println("experiment 01 — emergence (SIMULATED data). seed = ", SEED)
    a = panel_emergence()
    println("  A  one ensemble → CND fit: x★ = ", round(a.xmid, digits = 3),
            ", σ_x = ", round(a.sigmax, digits = 3), " (true σθ = ", a.σθ, ")")
    panel_sigma_recovery()
    println("  B  σ_curve = SD(θ) sweep written")
    mm = panel_cnd_map()
    println("  C  CND-fit max residuals: ",
            join([string(k, "=", round(v, sigdigits = 2)) for (k, v) in mm], "  "))
    println("results → ", OUT)
end

main()
