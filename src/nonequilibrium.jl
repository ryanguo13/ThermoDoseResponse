# nonequilibrium.jl — M3
# ATP-driven cycles; entropy production; dissipated free energy.
# Refs: CLAUDE.md §2 (P3), §4 (M3 novel contribution); docs/theory.md §4 (P3 [conjecture]),
#       docs/P3_nonequilibrium_derivation.md.
#
# Living signalling modules are DRIVEN (ATP hydrolysis, covalent-modification cycles),
# not at equilibrium. This module builds a concrete minimal driven cycle (e.g. a
# push–pull covalent-modification switch fuelled by ATP), sustains a drive ΔG_drive,
# and computes steady-state flux J, entropy-production rate σ̇, and dissipated free
# energy per cycle. It supplies the driven threshold distribution used by asymmetry.jl.
#
# Planned API (M3):
#     push_pull_cycle(...)           -> driven ReactionSystem (Wegscheider-consistent)
#     entropy_production(sol)        -> σ̇  [kJ·mol⁻¹·K⁻¹·s⁻¹]
#     dissipation_per_cycle(sol)     -> ΔG_drive dissipated per cycle
#
# STATUS: the dissipation ⇔ asymmetry SCALING is a CONJECTURE (P3), not yet derived.
# Separate proven / simulated / conjectured in every docstring here (CLAUDE.md §6).
#
# PLACEHOLDER — no implementation at M0.
