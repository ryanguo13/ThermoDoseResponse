# chempotential.jl — M1
# Unit-safe chemical-potential ⇔ log-dose axis.
# Refs: CLAUDE.md §2; docs/theory.md §2 (axis identity, [exact]).
#
# Axis identity (Eq. 2.1–2.2):
#     μ = μ° + RT·ln(c/c°)        ⇔     x₁₀ = log₁₀(c/c°) = (μ − μ°)/(RT·ln10)
# The log-dose axis is an affine image of the ligand chemical potential; the slope
# RT·ln10 (≈ 5.71 kJ·mol⁻¹ per decade at 298.15 K) is the free-energy cost of one
# order of magnitude in dose. The RT·ln10 factor is NEVER hard-coded away — it is
# computed from R, T with explicit units.

"Molar gas constant R (Unitful, J·K⁻¹·mol⁻¹)."
const R_GAS = Unitful.R

"Standard temperature used as the default when none is given (298.15 K)."
const T_STANDARD = 298.15u"K"

# Reduce a (possibly Unitful, possibly already-plain) dimensionless value to a Real.
# Essential for correctness: e.g. (kJ/mol)/(J/mol) is a *dimensionless Quantity* whose
# raw number is 10⁻³ off until converted through NoUnits. Do not ustrip without convert.
_dimensionless(x::Real) = float(x)
_dimensionless(x::Unitful.AbstractQuantity) = ustrip(uconvert(NoUnits, x))

"""
    rtln10(T = T_STANDARD) -> free energy per decade  [exact]

RT·ln10 — the free-energy cost of one order of magnitude in dose, i.e. the slope of
μ versus log₁₀(dose) (docs/theory.md Eq. 2.2). `T` is a Unitful temperature; the result
carries energy-per-mole units (≈ 5.7076 kJ·mol⁻¹/decade at 298.15 K).
"""
rtln10(T = T_STANDARD) = R_GAS * T * log(10)

"""
    mu_from_logdose(x10; T = T_STANDARD, μ0) -> μ   [exact]

Chemical potential from the conventional log-dose axis x₁₀ = log₁₀(c/c°):
    μ = μ° + RT·ln10 · x₁₀     (Eq. 2.2).
`x10` is dimensionless; `μ0` is the standard chemical potential μ° (energy·mol⁻¹).
"""
mu_from_logdose(x10; T = T_STANDARD, μ0) = μ0 + rtln10(T) * x10

"""
    logdose_from_mu(μ; T = T_STANDARD, μ0) -> x10   [exact]

Inverse of [`mu_from_logdose`](@ref): x₁₀ = (μ − μ°)/(RT·ln10)  (Eq. 2.2).
Round-trips with `mu_from_logdose` to machine precision.
"""
logdose_from_mu(μ; T = T_STANDARD, μ0) = _dimensionless((μ - μ0) / rtln10(T))

"""
    mu_from_conc(c; T = T_STANDARD, μ0, c0 = 1u"mol/L") -> μ   [exact, assumes A1]

Chemical potential from concentration: μ = μ° + RT·ln(c/c°)  (Eq. 2.1). Assumes ideal-
dilute activity a ≈ c/c° (docs/theory.md assumption A1). `c0` is the standard concentration c°.
"""
mu_from_conc(c; T = T_STANDARD, μ0, c0 = 1u"mol/L") =
    μ0 + R_GAS * T * log(_dimensionless(c / c0))

"""
    logdose(c; c0 = 1u"mol/L") -> x10

The conventional dose–response axis x₁₀ = log₁₀(c/c°).
"""
logdose(c; c0 = 1u"mol/L") = log10(_dimensionless(c / c0))

"""
    conc_from_logdose(x10; c0 = 1u"mol/L") -> c

Inverse of [`logdose`](@ref): c = c° · 10^x₁₀.
"""
conc_from_logdose(x10; c0 = 1u"mol/L") = c0 * 10.0^x10
