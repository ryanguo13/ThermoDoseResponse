# Theory notes — ThermoDoseResponse

Reference for the whole project. Text and math only; no code. Every claim below is tagged with its
status: **[exact]** (follows from the stated model), **[testable]** (a prediction we can check),
or **[conjecture]** (not yet derived — do not present as established).

---

## 1. Symbol table

| Symbol | Meaning | Units |
|---|---|---|
| c | ligand (stimulus) concentration | mol·L⁻¹ (M) |
| c° | standard concentration (reference) | M (usually 1 M) |
| a | thermodynamic activity, a = γc/c° ≈ c/c° (ideal) | dimensionless |
| μ | chemical potential of the ligand | kJ·mol⁻¹ |
| μ° | standard chemical potential | kJ·mol⁻¹ |
| R | gas constant | kJ·mol⁻¹·K⁻¹ |
| T | absolute temperature | K |
| RT | thermal energy scale | kJ·mol⁻¹ |
| x₁₀ | log₁₀(c/c°), the conventional dose–response axis | dimensionless |
| θ | activation free-energy threshold of a single switch/responder | kJ·mol⁻¹ |
| θ₀ | mean threshold across the ensemble | kJ·mol⁻¹ |
| σ_θ | standard deviation of thresholds (free-energy units) | kJ·mol⁻¹ |
| p(θ) | threshold density across the ensemble | (kJ·mol⁻¹)⁻¹ |
| R(μ) | response = fraction of ensemble activated at chemical potential μ | dimensionless (0–1) |
| Φ(·) | standard normal cumulative distribution function | dimensionless |
| CND | cumulative normal distribution response law | — |
| EC50 | dose at half-maximal response | M |
| ΔG_drive | free energy dissipated per cycle by a nonequilibrium drive | kJ·mol⁻¹ |
| σ̇ | entropy-production rate of the driven module | kJ·mol⁻¹·K⁻¹·s⁻¹ |
| J | reaction/cycle flux | mol·L⁻¹·s⁻¹ |

Convention: free energies in kJ·mol⁻¹; when convenient, express thresholds in units of RT
(dimensionless) so the axis identity is transparent.

---

## 2. The axis identity **[exact]**

For an ideal-dilute ligand the chemical potential is

    μ = μ° + RT · ln(c/c°).                                   (2.1)

Writing the conventional axis x₁₀ = log₁₀(c/c°) and using ln = ln10 · log₁₀,

    μ − μ° = RT · ln10 · x₁₀   ⇔   x₁₀ = (μ − μ°) / (RT · ln10).   (2.2)

So the log-dose axis is an **affine image of the ligand chemical potential**. The slope RT·ln10
(≈ 5.7 kJ·mol⁻¹ per decade at 298 K) is the free-energy cost of one order of magnitude in dose.

Practical rule for code: any conversion between x₁₀ and μ must carry the factor RT·ln10 and explicit
units. Do not treat "one log unit" as dimensionless free energy.

---

## 3. From an ensemble of switches to the CND

### 3.1 Setup **[exact given the model]**

Idealize each responder i (receptor, signalling unit, or cell) as a binary switch that turns ON when
the local ligand chemical potential exceeds its own activation free-energy threshold θ_i:

    responder i is ON  ⇔  μ ≥ θ_i.                            (3.1)

Let the thresholds be distributed across the ensemble with density p(θ). The measured (graded)
response is the activated fraction:

    R(μ) = P(θ ≤ μ) = ∫_{-∞}^{μ} p(θ) dθ = F_θ(μ),            (3.2)

the cumulative distribution of thresholds. This is the mechanistic core: **the dose–response curve
is the CDF of the activation-free-energy distribution.**

### 3.2 Gaussian thresholds ⇒ CND **[exact given A4]**

If p(θ) = N(θ₀, σ_θ²) then

    R(μ) = Φ((μ − θ₀)/σ_θ).                                   (3.3)

Substituting the axis identity (2.2), in the conventional coordinate x₁₀:

    R(x₁₀) = Φ((x₁₀ − x*)/σ_x),                               (3.4)
      with   x*   = (θ₀ − μ°)/(RT·ln10)      (curve midpoint)
             σ_x  = σ_θ /(RT·ln10)           (curve width, in decades).

Equation (3.4) is exactly the empirical CND law reported for log-dose response. The reframing adds a
mechanistic-thermodynamic reading of its two parameters:

- **midpoint ↔ mean activation free energy.** At R = ½, μ = θ₀, hence
      log₁₀(EC50) = (θ₀ − μ°)/(RT·ln10),  i.e.  θ₀ = μ° + RT·ln10 · log₁₀(EC50).   (3.5)
  The classical EC50 is a mean threshold free energy.
- **width ↔ threshold heterogeneity.** σ_x = σ_θ/(RT·ln10). A steep, switch-like curve is a
  thermodynamically **homogeneous** ensemble (small σ_θ); a shallow curve is heterogeneous.
- **symmetry** of the log-dose curve is inherited from the symmetry of the Gaussian p(θ).

This is the "mechanistic–statistical–thermodynamic triality": the same CND is a Gaussian CDF
(statistics), an ensemble of switches (mechanism), and a distribution of activation free energies
(thermodynamics).

---

## 4. Predictions

### P1 — width equals single-cell threshold spread **[exact model relation; empirically testable]**

From (3.4), σ_x·(RT·ln10) = σ_θ = SD of single-cell activation free energies. Given a measured
single-cell threshold distribution, the bulk-curve width is predicted with **no free parameters**
after calibrating the axis. Test: overlay σ_θ measured single-cell against σ_θ inferred from the bulk
curve.

*Data status:* no in-hand data. Public single-cell threshold datasets are scarce, so P1 is first shown
on **synthetic** ensembles (known σ_θ → recover it from the simulated bulk curve), with definitive
validation deferred to collaborator FRET data. State this limitation explicitly wherever P1 appears.

### P2 — van 't Hoff temperature signature **[testable]**

Because the true axis is μ/RT, temperature enters twice: through RT in the axis slope (2.2) and
through the temperature dependence of θ₀ (van 't Hoff). Measuring a dose–response family at several
temperatures predicts a specific comovement of midpoint x* and width σ_x that a purely statistical
CND fit has no reason to obey. This cleanly separates the thermodynamic model from a bare curve fit.

### P3 — nonequilibrium drive breaks CND symmetry **[conjecture — to be derived]**

Living signalling/metabolic modules are driven (ATP hydrolysis, covalent-modification cycles), not at
equilibrium. Conjecture: a sustained drive shifts and **skews** the effective threshold distribution
p(θ) by an amount controlled by the dissipated free energy per cycle ΔG_drive (equivalently the
entropy-production rate σ̇), so that:

- ΔG_drive → 0 : symmetric CND recovered (equilibrium limit).
- ΔG_drive > 0 : predictable asymmetry (and hysteresis), with the deviation from CND growing with
  ΔG_drive.

Then the **residuals of a CND fit become a readout of how far from equilibrium the module operates**,
linking this framework to bistability/hysteresis (loop area = dissipated free energy) and to
metabolic driving-force/flux analysis.

*Status:* this scaling is **not yet derived**. Required work: (i) pick a concrete minimal driven cycle
(e.g., a push–pull covalent-modification switch fuelled by ATP), (ii) derive how its steady-state
activation threshold distribution depends on ΔG_drive, (iii) obtain the leading-order asymmetry vs.
dissipation relation, (iv) confirm numerically. Do not state P3 as a result until (i)–(iv) are done.

---

## 5. Assumptions (and where they break)

- **A1 — ideal/dilute activity:** a ≈ c/c°. Breaks with crowding, strong non-ideality, or when
  activity coefficients vary over the dose range. Fix: use activities, keep (2.1) with a instead of c.
- **A2 — binary threshold switches:** each responder is ON/OFF at a threshold in μ; graded responses
  are ensemble averages. Genuinely graded single-unit responses require replacing (3.1) with a
  single-unit response function; then R(μ) is a convolution, not a plain CDF.
- **A3 — independent, stationary thresholds:** p(θ) is fixed during measurement and thresholds are
  independent across the ensemble. Breaks under adaptation, feedback, or cell–cell coupling.
- **A4 — Gaussian p(θ):** justified when the threshold is a sum of many small independent free-energy
  contributions (CLT), or as the maximum-entropy distribution given only a mean and variance. **This
  is the theory's main soft spot.** It fails for (i) a few dominant contributions, (ii) strong
  correlations, (iii) multimodal subpopulations — each predicts a *specific* departure from the CND
  that experiment 01 should map (Gaussian vs. skewed vs. bimodal thresholds).
- **A5 — quasi-static / equilibrium baseline:** the CND derivation assumes near-equilibrium
  measurement. P3 is precisely the controlled relaxation of A5.

---

## 6. Open theoretical questions

- When is p(θ) Gaussian, and what is the exact map from threshold-distribution shape to dose–response
  shape (skew, kurtosis, multimodality)?
- Derive the P3 dissipation↔asymmetry scaling from a concrete driven cycle (see P3 status).
- Does a single free-energy axis unify Hill (equilibrium, cooperative), CND (heterogeneous threshold),
  and max–min-driving-force pathway design as special cases?
- Does the nonequilibrium asymmetry index change in disease states (e.g., insulin resistance as a
  shift in the activation-free-energy landscape of metabolic signalling)?

---

## 7. Anchor references (verify before use — do not cite from memory)

- Wang G., *A more holistic view of the logarithmic dose–response curve offers greater insights into
  insulin responses*, J Biol Chem 2025;301(1):108037 — CND law, mechanistic–statistical duality.
- Guo J. et al., *Make uphill thermodynamics downhill in pathway design*, Trends Biotechnol (invited,
  TIBTECH-D-26-00086) — driving-force / MDF framing.
- Nonequilibrium thermodynamics of biochemical networks; entropy production (Beard & Qian, and
  related) — for P3.
- Max–min driving force / thermodynamic pathway analysis (Noor et al.).
- Ultrasensitivity, Hill-function limitations, and single-cell dose–response heterogeneity — general.

*(Every DOI, author list, and year must be checked against the source before it enters the paper.)*
