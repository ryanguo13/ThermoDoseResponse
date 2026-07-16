# asymmetry.jl — M3
# P3 nonequilibrium asymmetry: skew of the dose–response, its drive-dependent increment, and
# the CND-fit residual read as a distance-from-equilibrium measurement.
# Refs: CLAUDE.md §2 (P3); docs/P3_nonequilibrium_derivation.md (R3, R4, §6); docs/theory.md §4.
#
# A symmetric CND is the equilibrium baseline (docs/P3 §2). Structural (multi-state) skew and
# nonequilibrium drive both break that symmetry; the DRIVE-DEPENDENT increment is the clean
# nonequilibrium signature (R3), and near equilibrium it scales as √(dissipation) (R4).

# linear interpolation on an ascending grid (for reflecting curves about a center)
function _lininterp(xs, ys, x)
    x ≤ xs[1] && return ys[1]
    x ≥ xs[end] && return ys[end]
    i = searchsortedlast(xs, x)
    t = (x - xs[i]) / (xs[i + 1] - xs[i])
    return ys[i] + t * (ys[i + 1] - ys[i])
end

"""
    response_sensitivity(μ, R) -> (x, s)

Finite-difference sensitivity s = dR/dμ at bin midpoints x — the density of activation over
the chemical-potential axis. Its shape (skew) is the nonequilibrium observable.
"""
function response_sensitivity(μ, R)
    x = collect(float.(μ)); y = collect(float.(R))
    return (x[1:end-1] .+ x[2:end]) ./ 2, diff(y) ./ diff(x)
end

"""
    curve_skew(μ, R) -> γ₁

Standardized skewness of the sensitivity density ∂R/∂μ. ≈ 0 for a symmetric CND and for the
two-state driven switch (R1, which only shifts); nonzero once the switch has ≥3 states or is
driven (R3).
"""
function curve_skew(μ, R)
    x, s = response_sensitivity(μ, R)
    w = max.(s, 0.0)
    W = sum(w)
    W > 0 || return 0.0
    w ./= W
    m1 = sum(w .* x)
    d = x .- m1
    m2 = sum(w .* d .^ 2)
    m3 = sum(w .* d .^ 3)
    return m2 > 0 ? m3 / m2^1.5 : 0.0
end

"""
    drive_skew_increment(skewA, skew0) -> Δskew   [R3]

Drive-dependent skew increment Δskew(A) = skew(A) − skew(0). Subtracting the structural skew
at A = 0 isolates the nonequilibrium part; near equilibrium Δskew ∝ A, and with Φ ∝ A² this
gives Δskew ∝ √Φ (R4).
"""
drive_skew_increment(skewA, skew0) = skewA - skew0

"""
    symmetry_residual(μ, R; center) -> (offset, S)

Reflection-symmetry-breaking functional S(x) = R(center+x) + R(center−x) − 1, sampled on
offsets x that stay within the grid (curve reflected about `center` by linear interpolation).
S ≡ 0 for a curve symmetric about `center` (equilibrium CND); S = O(A) under drive (docs/P3 §5.1).
"""
function symmetry_residual(μ, R; center)
    xs = collect(float.(μ)); ys = collect(float.(R))
    half = min(center - xs[1], xs[end] - center)
    offs = collect(range(0, half; length = length(xs)))
    S = [(_lininterp(xs, ys, center + h) + _lininterp(xs, ys, center - h) - 1) for h in offs]
    return offs, S
end

"""
    asymmetry_index(μ, R) -> ρ   [P3 operational readout]

RMS magnitude of the ANTISYMMETRIC part of the residual of a best-fit CND, reflected about the
fitted midpoint. This turns the residual of a symmetric-CND fit into a nonequilibrium
measurement (CLAUDE.md §2 P3; docs/P3 §6): ρ ≈ 0 for a symmetric curve and grows with the
drive-dependent skew. It is a scalar distance-from-equilibrium proxy, not itself ΔA.
"""
function asymmetry_index(μ, R)
    xs = collect(float.(μ)); ys = collect(float.(R))
    f = fit_cnd(xs, ys)
    resid = ys .- cnd_response.(xs; xmid = f.xmid, sigmax = f.sigmax)
    m = f.xmid
    half = min(m - xs[1], xs[end] - m)
    offs = range(0, half; length = length(xs))
    anti = [0.5 * (_lininterp(xs, resid, m + h) - _lininterp(xs, resid, m - h)) for h in offs]
    return sqrt(sum(abs2, anti) / length(anti))
end
