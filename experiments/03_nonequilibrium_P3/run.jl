# experiments/03_nonequilibrium_P3 — M3 (novel contribution): data generation
# Sweep the ATP drive A and show the P3 results: R1 threshold shift (no skew), dissipation
# peaked at the midpoint, R3 drive-dependent skew, and R4 asymmetry ∝ √dissipation.
# Refs: CLAUDE.md §4 (M3); docs/P3_nonequilibrium_derivation.md (R1–R4, §8 E3.1–E3.4).
#
# ALL DATA IS SIMULATED from the derived closed forms (CLAUDE.md §8). Deterministic (no RNG).
# Writes tidy tables into ./results/; ./plot.py (uv env) renders the figure.
#
#   julia --project=. experiments/03_nonequilibrium_P3/run.jl

using ThermoDoseResponse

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

# R1 two-state driven switch parameters
const ωK, ωP, β = 1.0, 0.4, 1.0
# R3 three-state driven cycle parameters
const K3 = (k12 = 1.0, k23 = 0.5, k31 = 2.0)

# ── A: R1 two-state response — rigid threshold shift, no skew ────────────────────────
function panel_A()
    u = collect(-8.0:0.05:8.0)
    header = ["u"]; cols = Any[u]
    for A in (0.0, 1.0, 2.0, 3.0)
        push!(cols, twostate_response.(u; A = A, ωK = ωK, ωP = ωP, β = β))
        push!(header, "R_A$(A)")
    end
    writecsv(joinpath(OUT, "A_twostate_curves.csv"), header, cols...)
    # θ_eff = θ + u*(A) shifts linearly with slope −χ (R1a)
    Ag = collect(0.0:0.2:3.0)
    χ = duty_fraction(ωK, ωP)
    writecsv(joinpath(OUT, "A_theta_shift.csv"), ["A", "u_star", "linear_minus_chiA"],
             Ag, [twostate_shift(A; ωK = ωK, ωP = ωP, β = β) for A in Ag], -χ .* Ag)
    return χ
end

# ── B: R1 dissipation Φ(u) peaks at the dose–response midpoint ───────────────────────
function panel_B()
    u = collect(-8.0:0.05:8.0)
    header = ["u"]; cols = Any[u]
    for A in (0.5, 1.0, 2.0)
        push!(cols, [dissipation(twostate_current(x; A = A, ωK = ωK, ωP = ωP, β = β), A) for x in u])
        push!(header, "Phi_A$(A)")
    end
    writecsv(joinpath(OUT, "B_dissipation.csv"), header, cols...)
end

# ── C+D: R3 drive-dependent skew and the R4 asymmetry ∝ √dissipation scaling ─────────
function panel_CD()
    u = collect(-9.0:0.03:9.0)
    Δu = u[2] - u[1]
    curve(A) = [threestate_response(x; A = A, K3...) for x in u]
    Φtot(A) = A * sum(threestate_current(x; A = A, K3...) for x in u) * Δu   # ∫ A·J du ≥ 0
    s0 = curve_skew(u, curve(0.0))
    Ag = collect(0.0:0.1:2.0)
    skews = [curve_skew(u, curve(A)) for A in Ag]
    dskew = skews .- s0
    Φs = [Φtot(A) for A in Ag]
    writecsv(joinpath(OUT, "CD_scaling.csv"), ["A", "skew", "dskew", "Phi", "sqrtPhi"],
             Ag, skews, dskew, Φs, sqrt.(max.(Φs, 0.0)))
    return s0, dskew[2] / Ag[2]   # structural skew, and Δskew/A near equilibrium
end

function main()
    println("experiment 03 — nonequilibrium P3 (SIMULATED from derived closed forms)")
    χ = panel_A()
    println("  A  two-state: χ = ", round(χ, digits = 3), " (θ_eff slope = −χ), no skew")
    panel_B()
    println("  B  dissipation Φ(u) written (peaks at midpoint)")
    s0, slope = panel_CD()
    println("  C  three-state structural skew(0) = ", round(s0, sigdigits = 3),
            ";  Δskew/A|₀ ≈ ", round(slope, sigdigits = 3), " (R3 linear)")
    println("  D  Δskew vs √Φ scaling written (R4)")
    println("results → ", OUT)
end

main()
