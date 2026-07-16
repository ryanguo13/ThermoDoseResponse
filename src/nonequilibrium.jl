# nonequilibrium.jl — M3 (novel contribution)
# ATP-driven cycles: steady states, cycle current, entropy production, dissipation.
# Refs: CLAUDE.md §2 (P3), §4 (M3); docs/P3_nonequilibrium_derivation.md (R1–R4).
#
# Conventions (from the derivation doc): β = 1/RT; u = μ − θ (ligand input relative to a
# switch's intrinsic threshold); A = Δμ_ATP = cycle drive/affinity ≥ 0. Working in RT units
# (β = 1) makes u and A dimensionless. Local detailed balance: the product of forward/backward
# rate ratios around a cycle equals e^{βA}; the ligand is a catalyst, so μ cancels from the
# affinity (affinity = A alone).
#
# STATUS TAGS mirror the doc: R1 [exact], R2 [verified], R3 [verified], R4 [exact/general].

_logistic(x) = 1 / (1 + exp(-x))

# ── R1: two-state driven switch [exact] ─────────────────────────────────────────────
# Kinase arc (ATP-driven, attempt rate ωK) and phosphatase arc (passive, ωP), symmetric
# input tilt. Steady-state ON probability collapses to a *shifted logistic*: the drive only
# shifts the threshold; the shape stays symmetric (no skew). docs/P3 §3, eq. (R1).

"""
    twostate_response(u; A, ωK, ωP, β=1.0) -> r ∈ (0,1)   [exact, R1]

Steady-state ON probability of the two-state driven switch,
r = (f_K+f_P)/(f_K+f_P+b_K+b_P). Equals `_logistic(β(u − u*(A)))` to machine precision.
"""
function twostate_response(u; A, ωK, ωP, β = 1.0)
    fK = ωK * exp(β * (u + A) / 2); bK = ωK * exp(-β * (u + A) / 2)
    fP = ωP * exp(β * u / 2);       bP = ωP * exp(-β * u / 2)
    return (fK + fP) / (fK + fP + bK + bP)
end

"""
    twostate_shift(A; ωK, ωP, β=1.0) -> u*(A)   [exact, R1]

Drive-induced threshold shift u*(A) = RT·ln[(ωK e^{−βA/2}+ωP)/(ωK e^{βA/2}+ωP)] (≤ 0 for
A ≥ 0). The effective threshold is θ_eff(A) = θ + u*(A) = θ − χA + O(A²), χ = ωK/(ωK+ωP).
"""
twostate_shift(A; ωK, ωP, β = 1.0) =
    (log(ωK * exp(-β * A / 2) + ωP) - log(ωK * exp(β * A / 2) + ωP)) / β

"""
    duty_fraction(ωK, ωP) -> χ ∈ (0,1)   [exact, R1a]

Fraction of transitions routed through the driven (kinase) arc, χ = ωK/(ωK+ωP); this is
the leading threshold-shift coefficient, dθ_eff/dA|₀ = −χ.
"""
duty_fraction(ωK, ωP) = ωK / (ωK + ωP)

"""
    twostate_current(u; A, ωK, ωP, β=1.0) -> J   [exact, R1b]

Steady-state cycle (ATP-turnover) current J = ωK ωP sinh(βA/2)/[ωK cosh(β(u+A)/2)+ωP cosh(βu/2)].
J ∝ sinh(βA/2) ⇒ near equilibrium J ≈ const·A; the denominator is smallest in the transition
region, so dissipation peaks at the dose–response midpoint.
"""
twostate_current(u; A, ωK, ωP, β = 1.0) =
    ωK * ωP * sinh(β * A / 2) / (ωK * cosh(β * (u + A) / 2) + ωP * cosh(β * u / 2))

# ── generic driven-cycle thermodynamics ─────────────────────────────────────────────

"""
    dissipation(J, A) -> Φ   [exact]

Free-energy dissipation rate Φ = A·J of a driven cycle carrying net current J at affinity A.
Near equilibrium J ∝ A ⇒ Φ ∝ A² (R1′).
"""
dissipation(J, A) = A * J

"""
    entropy_production(J, A; T=1.0) -> σ̇   [exact]

Entropy-production rate σ̇ = Φ/T = A·J/T.
"""
entropy_production(J, A; T = 1.0) = A * J / T

"""
    ness(G) -> π   [exact]

Nonequilibrium steady-state distribution: the normalized null vector of a generator matrix
`G` in `dp/dt = G p` convention (off-diagonal G[i,j] = rate j→i, columns sum to zero).
"""
function ness(G)
    v = nullspace(G)
    size(v, 2) == 1 || throw(ArgumentError("generator does not have a unique steady state"))
    p = vec(v)
    return p ./ sum(p)
end

# ── R3: three-state driven cycle [verified] ─────────────────────────────────────────
# States 1 (OFF, unbound) → 2 (OFF, bound) → 3 (ON) → 1. Ligand binds on 1↔2 (carries +u),
# ATP-driven activation on 2↔3 (carries A), release on 3↔1 (carries −u) so μ cancels and the
# cycle affinity is A. A two-state switch cannot skew; three states can. docs/P3 §5.

function _threestate_generator(u; A, k12, k23, k31, β = 1.0)
    w12 = k12 * exp(β * u / 2);  w21 = k12 * exp(-β * u / 2)   # 1↔2 binding (+u)
    w23 = k23 * exp(β * A / 2);  w32 = k23 * exp(-β * A / 2)   # 2↔3 drive (A)
    w31 = k31 * exp(-β * u / 2); w13 = k31 * exp(β * u / 2)    # 3↔1 release (−u)
    G = [-(w12 + w13)   w21           w31;
          w12          -(w21 + w23)   w32;
          w13           w23          -(w31 + w32)]
    return G, (; w12, w21, w23, w32, w31, w13)
end

"""
    threestate_response(u; A, k12, k23, k31, β=1.0) -> r ∈ (0,1)   [verified, R3]

Steady-state ON probability (state 3) of the three-state driven cycle. Not a shifted logistic
when A ≠ 0: it carries a structural skew already at A = 0, plus a drive-dependent skew increment.
"""
function threestate_response(u; A, k12, k23, k31, β = 1.0)
    G, _ = _threestate_generator(u; A, k12, k23, k31, β)
    return ness(G)[3]
end

"""
    threestate_current(u; A, k12, k23, k31, β=1.0) -> J   [verified, R3]

Net steady-state cycle current J = w12·π₁ − w21·π₂ (equal around the loop at steady state).
"""
function threestate_current(u; A, k12, k23, k31, β = 1.0)
    G, w = _threestate_generator(u; A, k12, k23, k31, β)
    π = ness(G)
    return w.w12 * π[1] - w.w21 * π[2]
end

# ── R2: covalent push–pull requires drive [verified] ────────────────────────────────
# A kinase (ATP-driven, ligand-activated) opposes a phosphatase (passive). Phosphorylation
# flux vanishes without ATP, so the ligand-induced response is gated by (e^{βA}−1): at A = 0
# there is NO dose–response (a catalyst cannot move an equilibrium). docs/P3 §4.

"""
    pushpull_response(u; A, ωK, ωP, β=1.0) -> r ∈ [0,1)   [verified, R2]

ON fraction of a minimal covalent push–pull switch, r = k_kin/(k_kin+k_phos) with
k_kin = ωK·e^{βu}·(e^{βA}−1) (ligand- and drive-gated) and k_phos = ωP (passive). At A = 0,
k_kin = 0 ⇒ r ≡ 0 for all doses: the covalent dose–response is intrinsically nonequilibrium.
"""
function pushpull_response(u; A, ωK, ωP, β = 1.0)
    kkin = ωK * exp(β * u) * (exp(β * A) - 1)
    return kkin / (kkin + ωP)
end

"""
    pushpull_amplitude(A; ωK, ωP, β=1.0, window=6.0) -> Δr   [verified, R2]

Ligand-induced response amplitude r(+window; A) − r(−window; A) over a fixed dose window.
→ 0 as A → 0, with amplitude ∝ (e^{βA}−1) at small drive.
"""
pushpull_amplitude(A; ωK, ωP, β = 1.0, window = 6.0) =
    pushpull_response(window; A, ωK, ωP, β) - pushpull_response(-window; A, ωK, ωP, β)
