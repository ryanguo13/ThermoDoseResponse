# kinetics.jl — M2
# Reversible reaction kinetics constrained to thermodynamic consistency.
# Refs: CLAUDE.md §6 (Wegscheider/Haldane invariant — non-negotiable, tested); docs/theory.md §3.1.
#
# Model: a ligand-gated binary switch as a 4-state thermodynamic box (MWC-like):
#   R   unbound-off   Rs  unbound-on   RL  bound-off   RsL  bound-on
# with four forward reactions. Ligand activity is folded into the effective binding rate
# (pseudo-first-order), so the four reactions form ONE closed cycle ⇒ exactly one
# Wegscheider constraint. The equilibrium constants K_j = k_j⁺/k_j⁻ are thermodynamically
# consistent iff, around the cycle, ∏ K_j^{γ_j} = 1 — equivalently ln K is minus the
# gradient of a single-valued state free-energy landscape. A driven cycle (M3) is exactly
# the controlled violation of this (∏ K^γ = exp(ΔG_drive/RT) ≠ 1).

"""
    switch_box_network() -> ReactionSystem

Catalyst reaction network for the forward reactions of the 4-state ligand-gated switch.
Reaction order (matches [`thermo_consistent_rates`](@ref)):
`(R→Rs, RL→RsL, R→RL, Rs→RsL)`. Backward rate constants are supplied separately to the
detailed-balance API; the network carries the structure (net stoichiometry) and can be
extended with reverse reactions for simulation in M3.
"""
function switch_box_network()
    return @reaction_network SwitchBox begin
        k_conf_u, R  --> Rs      # conformational OFF→ON, unbound
        k_conf_b, RL --> RsL     # conformational OFF→ON, bound
        k_bind_o, R  --> RL      # ligand binding, OFF state (activity folded into rate)
        k_bind_n, Rs --> RsL     # ligand binding, ON  state (activity folded into rate)
    end
end

"""
    equilibrium_constants(kf, kr) -> K

Haldane equilibrium constants K_j = k_j⁺/k_j⁻ for each reversible reaction j.
"""
equilibrium_constants(kf, kr) = kf ./ kr

"""
    reaction_cycles(rn) -> Matrix

Orthonormal basis of reaction-space cycles: columns γ with S·γ = 0, where
S = netstoichmat(rn) (species × reactions). A cycle is a closed loop of reactions;
an acyclic network returns a 0-column matrix (no Wegscheider constraints).
"""
reaction_cycles(rn) = nullspace(Matrix{Float64}(netstoichmat(rn)))

"""
    wegscheider_residuals(rn, kf, kr) -> Vector

Thermodynamic-consistency residuals: for each reaction cycle γ, r = Σ_j γ_j·ln(K_j) with
K = kf/kr. Detailed balance ⇔ every residual is 0 (Wegscheider: the product of equilibrium
constants around every cycle is 1). Derivation: consistent rates obey ln K = −Sᵀg for a
state free-energy vector g, so γᵀ·lnK = −(Sγ)ᵀg = 0 for any cycle. A nonzero residual means
the rate constants are thermodynamically inconsistent (or the cycle is driven, M3).
"""
function wegscheider_residuals(rn, kf, kr)
    lnK = log.(equilibrium_constants(kf, kr))
    C = reaction_cycles(rn)
    return [dot(view(C, :, j), lnK) for j in 1:size(C, 2)]
end

"""
    detailed_balance_holds(rn, kf, kr; atol=1e-8) -> Bool

True iff the rate constants satisfy detailed balance (all Wegscheider residuals ≈ 0).
This is the non-negotiable, tested invariant (CLAUDE.md §6): no network reaches an
experiment script without passing it.
"""
detailed_balance_holds(rn, kf, kr; atol = 1e-8) =
    all(r -> abs(r) < atol, wegscheider_residuals(rn, kf, kr))

"""
    thermo_consistent_rates(g; kr = ones(4)) -> (; kf, kr)   [proven consistent]

Forward/backward rate constants for [`switch_box_network`](@ref) from a state free-energy
vector `g = (g_R, g_Rs, g_RL, g_RsL)` in units of RT. For each forward reaction i→j the
Haldane relation k⁺/k⁻ = exp(−(g_j − g_i)) is imposed, so K derives from a single-valued
free-energy landscape and every Wegscheider residual is 0 BY CONSTRUCTION. Reaction order:
`(R→Rs, RL→RsL, R→RL, Rs→RsL)`.
"""
function thermo_consistent_rates(g; kr = ones(4))
    gR, gRs, gRL, gRsL = g
    Δg = (gRs - gR, gRsL - gRL, gRL - gR, gRsL - gRs)   # forward ΔG per reaction (RT units)
    kf = collect(kr) .* exp.(.-collect(Δg))
    return (; kf = kf, kr = collect(float.(kr)))
end
