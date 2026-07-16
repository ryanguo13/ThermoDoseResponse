# P3 — nonequilibrium drive and the dose–response curve: minimal driven-cycle derivation

Companion to `docs/theory.md`. This document upgrades **P3** from a conjecture to a set of
**derived** results by solving minimal driven cycles. Tags: **[exact]** (closed form, verified to
machine precision), **[verified]** (numerical), **[general]** (perturbative argument), **[remark]**
(extension, not derived here). All numerical checks were run against the closed forms below.

> **What P3 originally claimed (loosely):** "nonequilibrium drive skews the CND; the deviation from
> symmetry scales with dissipation." **What is actually true (this document):** the ATP drive A acts on
> the dose–response in **three distinct, separable ways** — it (1) *creates* the response in a covalent
> switch (no drive → no response), (2) *shifts the threshold* linearly in A, and (3) *modulates the
> skew*, with the drive-dependent part of the skew linear in A near equilibrium. Dissipation is
> quadratic in A near equilibrium, so the skew grows as √(dissipation), not linearly in it. The clean,
> identifiable nonequilibrium signature is the **drive-dependence** of threshold and skew.

---

## 0. Results at a glance

| # | Model | Result | Status |
|---|---|---|---|
| R1 | two-state ligand-tilted switch + drive | response = **rigidly shifted** symmetric logistic; θ_eff = θ − χA + O(A²); **no skew** | [exact] |
| R1′ | same | cycle current J ∝ sinh(βA/2); dissipation Φ = A·J ∝ A² near equilibrium, peaked at midpoint | [exact] |
| R2 | covalent push–pull (kinase+phosphatase) | **no dose–response at A = 0**; amplitude ∝ (e^{βA} − 1) at small A → the dose–response is intrinsically nonequilibrium | [verified] |
| R3 | ≥3-state driven cycle | reflection symmetry is protected by structural symmetry and broken by structure; the **drive-dependent skew increment** Δskew(A) = skew(A) − skew(0) is **linear in A** near equilibrium | [general]+[verified] |
| R4 | all | near equilibrium Φ ∝ A² ⇒ Δskew ∝ √Φ; direct control variable is A = Δμ_ATP | [exact]/[general] |

Notation: β = 1/RT; μ = ligand chemical potential; θ = intrinsic single-switch threshold;
u = μ − θ; A = Δμ_ATP = cycle drive (affinity) ≥ 0; σ(x) = 1/(1+e^{−x}).

---

## 1. Setup: how μ and A enter a switch

A responder is a switch with an OFF and an ON macrostate. Two things act on it:

- **Ligand chemical potential μ** tilts the OFF/ON free-energy balance. With a symmetric (load-shared)
  coupling, the input enters transitions as ±(μ−θ)/2. This is the equilibrium sensing term.
- **ATP drive A** is the free energy fed in around the modification cycle (kinase consumes ATP,
  phosphatase does not). By **local detailed balance**, the product of forward/backward rate ratios
  around the cycle equals e^{βA}; A is the cycle affinity. The ligand binds and later releases around
  the cycle, so μ cancels from the cycle affinity — the affinity is A alone, independent of μ (ligand
  is a catalyst/signal, not consumed).

Population response: R(μ; A) = ∫ r(μ − θ; A) p(θ) dθ, with single-switch response r and Gaussian
threshold density p(θ) = N(θ₀, σ²) (see `theory.md` §3).

---

## 2. Equilibrium baseline is symmetric [exact]

For any switch whose input tilts ON vs OFF symmetrically, the equilibrium (A = 0) ON probability is

    r_eq(u) = 1 / (1 + C e^{−βu}) ,

i.e. a logistic about its midpoint u* = (1/β)ln C. About the midpoint it satisfies the reflection
symmetry r_eq(u* + x) + r_eq(u* − x) = 1. Convolving symmetric logistics with a Gaussian p(θ) keeps
the population response symmetric — the CND of `theory.md`. **Any dose–response asymmetry is therefore
a signature of either multi-state structure or nonequilibrium drive.**

---

## 3. R1 — two-state driven switch: exact solution [exact]

Two channels connect OFF↔ON: a kinase arc (ATP-driven, attempt rate ω_K) and a phosphatase arc
(passive, ω_P). With symmetric input tilt and the drive A on the kinase arc:

    kinase:      f_K = ω_K e^{ β(u+A)/2 },   b_K = ω_K e^{ −β(u+A)/2 }
    phosphatase: f_P = ω_P e^{ βu/2 },       b_P = ω_P e^{ −βu/2 }

Steady-state ON probability of the two-state system:

    r(u; A) = (f_K + f_P) / (f_K + f_P + b_K + b_P).

Algebra collapses this to a **shifted logistic**:

    r(u; A) = σ( β (u − u*(A)) ),
    u*(A) = RT · ln[ (ω_K e^{−βA/2} + ω_P) / (ω_K e^{βA/2} + ω_P) ]   ( ≤ 0 for A ≥ 0 ).      (R1)

So the drive **only shifts the threshold**; the shape is unchanged and symmetric — **no skew**.
Small-drive expansion:

    θ_eff(A) = θ + u*(A) = θ − χ A + O(A²),   χ = ω_K / (ω_K + ω_P) ∈ (0,1).                 (R1a)

χ is the fraction of transitions routed through the driven (kinase) arc. Verified: the shifted-logistic
form holds to 1e−16, and dθ_eff/dA|₀ = −χ exactly.

### 3.1 Cycle current and dissipation [exact]

The steady-state ATP-turnover (cycle) current is

    J(u; A) = (f_K b_P − b_K f_P) / (f_K + f_P + b_K + b_P)
            = ω_K ω_P sinh(βA/2) / [ ω_K cosh(β(u+A)/2) + ω_P cosh(βu/2) ].                   (R1b)

Dissipation rate Φ = A · J and entropy-production rate σ̇ = Φ/T. Two consequences:

- **J ∝ sinh(βA/2)**, so near equilibrium J ≈ (const)·A and **Φ ≈ (const)·A²** (verified: Φ/A²
  constant across A). Dissipation is *quadratic* in the drive near equilibrium.
- The denominator is smallest in the transition region, so **dissipation peaks at the dose–response
  midpoint** (the EC50), then falls off in the saturated wings.

---

## 4. R2 — the covalent dose–response requires drive [verified]

Model the switch as a genuine push–pull cycle: a kinase (ATP-driven, activity scaling with ligand,
c(μ)) and a phosphatase. Kinase-arc equilibrium constant is shifted by the drive (K·e^{βA}); the
phosphatase arc is passive (K). Then

    r = (kinase_on + phosphatase_on) / (all four rates).

At **A = 0** the two arcs share the same equilibrium constant and the ON fraction is K/(1+K),
**independent of ligand** — the dose–response amplitude is exactly zero. For A > 0 the response turns
on, with small-drive amplitude ∝ (e^{βA} − 1) (verified: amplitude/(e^{βA}−1) is constant at small A).

**Interpretation.** In a covalent-modification switch the dose–response *is* a nonequilibrium object:
a catalyst cannot move an equilibrium, so a kinase/phosphatase pair can only produce a signal-dependent
steady state by burning ATP. This is the switch-level counterpart of zero-order ultrasensitivity
(Goldbeter–Koshland), which likewise requires dissipation. The drive gates existence, amplitude, and
sharpness of the curve.

---

## 5. R3 — skew: what the drive does to symmetry [general]+[verified]

A two-state switch cannot skew (R1). Skew needs **internal structure** (≥ 3 states, or unequal
kinase/phosphatase saturation K_K ≠ K_P). Minimal instance: a **3-state driven cycle**

    1 (OFF, unbound) → 2 (OFF, bound) → 3 (ON) → 1,

with ligand binding on 1→2 (carries +u), ATP-driven activation on 2→3 (carries the drive A), and
reset/release on 3→1 (carries −u, so ligand is conserved and the cycle affinity is A). Solving the
3-state steady state (generator nullspace) gives r(u; A) that is **not** a shifted logistic when A ≠ 0.

Key finding (verified):

- The 3-state switch has a **structural skew already at A = 0** (because ON is one state and OFF is
  two — a multi-state partition is generically asymmetric). So absolute skew is *not* a pure drive
  signature.
- The **drive-dependent increment** Δskew(A) = skew(A) − skew(0) **vanishes at A = 0 and is linear in
  A near equilibrium** (verified: Δskew/A → const ≈ 0.38–0.39 as A → 0 for the test cycle).

### 5.1 Why Δskew is O(A): perturbation argument [general]

Write r(u; A) = r_eq(u) + A·r₁(u) + O(A²). The equilibrium symmetry of §2 gives r_eq(u)+r_eq(−u)=1
about the midpoint. The symmetry-breaking functional S(u;A) ≡ r(u;A)+r(−u;A)−1 therefore satisfies

    S(u; A) = A · [ r₁(u) + r₁(−u) ] + O(A²).

The even part of r₁ is generically nonzero once the switch has ≥3 states (no symmetry forbids it), so
**S = O(A)**: the leading nonequilibrium symmetry breaking is linear in the drive. In the two-state
case the even part of r₁ vanishes identically (S ≡ 0), which is why two states give only a shift.

### 5.2 Ensemble dilution [general]

Third cumulants add under convolution, and the Gaussian p(θ) contributes zero, so the population
sensitivity ∂R/∂μ has third cumulant equal to the single-switch one, independent of σ. Hence the
**observable standardized skew scales as (var_switch + σ²)^{−3/2}**: heterogeneous ensembles (large σ)
*dilute* the skew as ~σ^{−3}. **Look for the nonequilibrium skew in sharp, homogeneous, switch-like
readouts**, not in shallow population curves.

---

## 6. R4 — dissipation scaling and the operational inversion

Combining R1′ and R3, near equilibrium:

    dissipation  Φ ∝ A²   (R1′),      drive-dependent skew  Δskew ∝ A   (R3)
    ⇒   Δskew ∝ √Φ   near equilibrium.                                                       (R4)

The **directly controllable** variable is the drive A = Δμ_ATP (set by the cellular energy charge
[ATP]/[ADP][Pi]). The clean experimental strategy is therefore not to read absolute skew but to
**modulate A and watch the curve move**:

- threshold shifts linearly: Δθ_eff ≈ −χ·ΔA  (R1a);
- skew shifts linearly: Δskew ≈ (const)·ΔA  (R3);
- response amplitude scales with A in a covalent readout (R2).

Inversion: the **drive-dependent, antisymmetric part** of the CND fit residual estimates ΔA/RT — a
label-free "distance-from-equilibrium" readout for the signalling module.

---

## 7. Correction to the original P3 statement

| Original conjecture | Corrected, derived statement |
|---|---|
| "Drive skews the CND." | Drive shifts the threshold (R1) and *modulates* skew; skew also has a structural (equilibrium) part. The **drive-dependent** skew increment is the nonequilibrium signature (R3). |
| "Deviation ∝ dissipation." | Deviation (skew, threshold shift) ∝ **A** (the drive); dissipation ∝ A²; so deviation ∝ **√dissipation** near equilibrium (R4). |
| (implicit: symmetric CND is the equilibrium baseline) | True only for structurally symmetric switches; multi-state switches carry structural skew even at equilibrium (R3). |
| (implicit: any switch shows the effect) | A two-state switch shows only a shift; skew needs ≥3 states; observable skew is diluted by ensemble heterogeneity as σ^{−3} (R3, §5.2). |

---

## 8. Predictions and how experiment 03 tests them

- **E3.1 (R1):** simulate the two-state driven switch; confirm shifted-logistic, θ_eff = θ − χA, and
  Φ ∝ A² peaked at the midpoint. (Closed forms above are the ground truth.)
- **E3.2 (R2):** covalent push–pull; show dose–response amplitude → 0 as A → 0 and amplitude ∝
  (e^{βA} − 1) at small drive.
- **E3.3 (R3):** 3-state cycle; extract skew(A); confirm Δskew(A) linear near 0; map the coefficient vs
  cycle topology; show σ^{−3} dilution by convolving with p(θ) of increasing width.
- **E3.4 (R4):** sweep A; verify Δskew ∝ √Φ near equilibrium; build the residual→ΔA estimator and test
  it on synthetic driven curves.
- **Data hook:** modulating cellular energy charge (or a driven BioModels insulin-AKT model, `data/`
  §C2) is the biological analogue of sweeping A.

**[remark] Hysteresis/bistability.** Adding positive feedback to the driven switch produces
bistability; the hysteresis-loop area then equals the free energy dissipated per cycle. This links R1–R4
to bistable-switch biology, but is an extension not derived here — flag as future work.

---

## 9. Symbols added beyond theory.md

| Symbol | Meaning |
|---|---|
| u = μ − θ | input relative to intrinsic threshold |
| ω_K, ω_P | kinase / phosphatase arc attempt rates |
| χ = ω_K/(ω_K+ω_P) | driven-arc duty fraction (threshold-shift coefficient) |
| f_K,b_K,f_P,b_P | forward/backward rates of the two arcs |
| J | steady-state cycle (ATP-turnover) current |
| Φ = A·J | dissipation rate; σ̇ = Φ/T entropy-production rate |
| r(u;A), R(μ;A) | single-switch / population response |
| S(u;A) | reflection-symmetry-breaking functional |
| Δskew(A) | drive-dependent skew increment = skew(A) − skew(0) |

*References to cite when this enters the paper: Goldbeter & Koshland (zero-order ultrasensitivity);
Hill / Qian (stochastic thermodynamics of cycles, local detailed balance); Onsager (linear response,
J ∝ A). Verify all before use.*
