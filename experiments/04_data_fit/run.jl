# experiments/04_data_fit — M4: fit CND vs skew-CND to a PUBLIC-MODEL-DERIVED dose–response.
# Source: Kubota2012 insulin→AKT model (BioModels MODEL1204060000; fetched, not committed —
# see data/raw/kubota2012/). We sweep the insulin input, integrate the ODE, and read the
# transient PEAK pAKT to build an insulin→pAKT dose–response; then fit the symmetric CND vs
# the skew-CND (thermodynamic/driven) model and compare them by WAIC (inference.jl).
#
# The dose–response is PUBLIC-MODEL-DERIVED and SIMULATED (a published mechanism integrated
# numerically), NOT experimental data — labelled as such (CLAUDE.md §8). Definitive fits to
# experimental insulin/AKT curves remain future work (data/data_README.md §D).
#
#   sh data/raw/kubota2012/fetch.sh                      # once — fetch the model (checksum-verified)
#   julia --project=. experiments/04_data_fit/run.jl
#
# NOTE on the RC stack: MTK's strict DAE-initialization needs a COMPLETE initial-condition map,
# so we read every species' initialAmount from the SBML and pass it explicitly.

using ThermoDoseResponse
using SBMLImporter, DifferentialEquations
import Catalyst
using Random
using Statistics: mean

const SEED = 20260717
const HERE = @__DIR__
const OUT = joinpath(HERE, "results")
mkpath(OUT)
const MODEL = normpath(joinpath(HERE, "..", "..", "data", "raw", "kubota2012", "MODEL1204060000_url.xml"))

function writecsv(path, header::Vector{String}, cols...)
    open(path, "w") do io
        println(io, join(header, ","))
        for i in 1:length(cols[1])
            println(io, join((col[i] for col in cols), ","))
        end
    end
end

function load_model()
    isfile(MODEL) || error("Model not found at $MODEL.\n  Run:  sh data/raw/kubota2012/fetch.sh")
    res = load_SBML(MODEL; massaction = false)
    Catalyst.complete(res isa Tuple ? res[1] : res)
end

# all species initialAmounts (needed as a complete u0 map for MTK init on the RC)
function initial_amounts()
    xml = read(MODEL, String)
    init = Dict{String,Float64}()
    for m in eachmatch(r"<species\b[^>]*?\bid=\"([^\"]+)\"[^>]*?\binitialAmount=\"([^\"]+)\"", xml)
        init[m.captures[1]] = parse(Float64, m.captures[2])
    end
    return init
end

# sweep insulin, read peak pAKT over the transient (insulin depletes, so steady state is baseline)
function simulate_dose_response(rn, init; ndose = 25)
    svars = Catalyst.unknowns(rn)
    base(v) = replace(string(v), "(t)" => "")
    u0map = [v => get(init, base(v), 0.0) for v in svars]
    pmap = [p => 1.0 for p in Catalyst.parameters(rn)]      # single compartment, size 1
    iidx = findfirst(v -> occursin("insulin", lowercase(string(v))), svars)
    doses = 10.0 .^ range(-1.0, 3.5; length = ndose)
    tspan = (0.0, 600.0)
    peaks = map(doses) do dose
        u0 = copy(u0map); u0[iidx] = svars[iidx] => dose
        sol = solve(ODEProblem(rn, u0, tspan, pmap), Rodas5P();
                    saveat = 2.0, abstol = 1e-9, reltol = 1e-9)
        maximum(sol[rn.pAKT])
    end
    return doses, peaks
end

function main()
    println("experiment 04 — CND vs skew-CND on Kubota2012 (PUBLIC-MODEL-DERIVED, SIMULATED). seed=", SEED)
    rn = load_model()
    init = initial_amounts()
    doses, peaks = simulate_dose_response(rn, init)

    x = log10.(doses)
    Rclean = peaks ./ maximum(peaks)                        # normalize response to [0,1]
    rng = MersenneTwister(SEED)
    Rmeas = clamp.(Rclean .+ 0.02 .* randn(rng, length(Rclean)), 1e-4, 1 - 1e-4)   # measurement noise
    writecsv(joinpath(OUT, "doseresponse.csv"),
             ["dose", "logdose", "peak_pAKT", "R_clean", "R_measured"],
             doses, x, peaks, Rclean, Rmeas)

    # Bayesian CND vs skew-CND comparison.
    cmp = compare_models(x, Rmeas; nsamples = 800, nadapt = 800, rng = MersenneTwister(SEED + 1))

    xg = collect(range(minimum(x), maximum(x); length = 200))
    Rcnd  = cnd_response.(xg; xmid = cmp.xmid.mean, sigmax = cmp.sigmax.mean)
    Rskew = skew_cnd_response.(xg; m = cmp.xmid.mean, s = cmp.sigmax.mean, ε = cmp.eps.mean)
    writecsv(joinpath(OUT, "fit_curves.csv"), ["x", "R_cnd", "R_skew"], xg, Rcnd, Rskew)
    writecsv(joinpath(OUT, "eps_posterior.csv"), ["eps"], vec(Array(cmp.chains.skew[:ε])))

    open(joinpath(OUT, "fit_summary.txt"), "w") do io
        println(io, "PUBLIC-MODEL-DERIVED (Kubota2012 / BioModels MODEL1204060000), SIMULATED. seed=$SEED")
        println(io, "response = normalized peak pAKT vs log10(insulin dose)")
        println(io, "x_star (log10 EC50) mean=$(cmp.xmid.mean)  95%=$(cmp.xmid.q)")
        println(io, "sigma_x mean=$(cmp.sigmax.mean)  95%=$(cmp.sigmax.q)")
        println(io, "eps (skew) mean=$(cmp.eps.mean)  95%=$(cmp.eps.q)")
        println(io, "WAIC cnd=$(cmp.waic_cnd)  skew=$(cmp.waic_skew)  delta=$(cmp.Δwaic)  favored=$(cmp.favored)")
    end

    println("  x*≈", round(cmp.xmid.mean, digits = 3), "  σ_x≈", round(cmp.sigmax.mean, digits = 3),
            "  ε≈", round(cmp.eps.mean, digits = 3),
            "  95% ε=[", round(cmp.eps.q[1], digits = 3), ",", round(cmp.eps.q[3], digits = 3), "]")
    println("  WAIC: cnd=", round(cmp.waic_cnd, digits = 2), " skew=", round(cmp.waic_skew, digits = 2),
            "  Δ=", round(cmp.Δwaic, digits = 2), "  favored=", cmp.favored)
    println("results → ", OUT)
end

main()
