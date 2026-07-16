# Free energy is the hidden axis of the dose–response curve: a thermodynamic foundation for the logarithmic law

*Opinion / Forum draft — target: Trends in Biotechnology (Forum or Opinion) · alt: Trends in Endocrinology & Metabolism, Trends in Cell Biology, or Cell Systems (Perspective)*

**Authors (proposed):** Junhua GUO, [Guanyu WANG], Peng XU, …
**Status:** working draft v0.2 — for internal discussion. P3 now aligned with the derived driven-cycle results (Box 1 / companion note). Bracketed items and the reference list are placeholders to be filled.

---

## Standfirst (≈60 words)

Biologists almost always plot responses against the *logarithm* of dose, and a recent holistic theory shows the resulting curve is a cumulative normal distribution (CND) with a "mechanistic–statistical duality." We argue the missing third face of this duality is **thermodynamic**: the log-dose axis *is* a chemical-potential axis, so the CND is the distribution of molecular activation free energies. This reframing turns a statistical fit into a mechanistic, testable, and computable theory.

---

## The puzzle: why does biology live in log-dose space?

Two habits are so universal in quantitative biology that we rarely question them. First, stimulus–response data — receptor occupancy, gene induction, kinase activation, insulin action — are plotted against **log(dose)**, not dose. Second, the resulting sigmoid is fitted with a Hill function, justified by Michaelis–Menten-type kinetics.

A recent holistic analysis [Wang, *JBC* 2024] showed that the Hill function is in fact the *wrong* default: across biological scales the log(dose)–response curve is better described by the **cumulative normal distribution (CND)**, Φ((x − μ)/σ), which explains empirical regularities the Hill function cannot — notably the striking symmetry of log-dose curves and their wide, tunable dynamic range. That work granted the CND a **mechanistic–statistical duality**: it is simultaneously a statistical object (a Gaussian CDF) and a mechanistic one (emerging from molecular events).

Here we complete the picture. We argue that the reason the axis must be logarithmic, and the reason the response is Gaussian-cumulative, are one and the same fact, and that fact is **thermodynamic**. The log-dose axis is a disguised free-energy axis; the CND is the distribution of activation free energies across an ensemble of molecular switches. This gives the dose–response curve a **mechanistic–statistical–thermodynamic triality** and, crucially, generates predictions that a purely statistical CND cannot.

---

## The core claim: log-dose is chemical potential

For a ligand at (thermodynamic) activity a ≈ concentration c, the chemical potential is

  μ = μ° + RT ln(c).          (1)

Therefore the experimental x-axis of every dose–response curve is, up to an affine rescaling, the ligand chemical potential:

  log₁₀(c) = (μ − μ°) / (RT ln 10).      (2)

This is not a metaphor. **"Log dose" is free energy in units of RT.** The near-universal choice of a logarithmic axis is not merely a plotting convenience for wide concentration ranges (the usual teleological explanation); it is the axis on which the driving force of the underlying reactions is *linear*. Biology plots against log-dose because biology responds to chemical potential.

Once this is accepted, the shape of the curve follows from a simple ensemble argument.

### From threshold heterogeneity to the CND

Consider a population of molecular "responders" — receptors, signalling units, or single cells — each of which switches from OFF to ON when the local ligand chemical potential μ exceeds its own **activation free-energy threshold** θ (equivalently, its critical driving force). Let the thresholds be distributed across the ensemble with density p(θ). The fraction activated at chemical potential μ is then the cumulative distribution

  R(μ) = P(θ < μ) = ∫_{−∞}^{μ} p(θ) dθ.     (3)

If the thresholds are set by the sum of many small, independent free-energy contributions (folding, binding, allosteric coupling, post-translational modification), the central limit theorem — or, more carefully, the maximum-entropy distribution given a fixed mean and variance — makes p(θ) Gaussian:

  p(θ) = N(θ₀, σ²)  ⇒  R(μ) = Φ((μ − θ₀)/σ) = **CND**.   (4)

Combining (2) and (4), the CND in log-dose space is exactly the CND that [Wang, *JBC* 2024] found empirically. But now every parameter has a thermodynamic meaning:

- **θ₀** (curve midpoint) = the *mean activation free energy* of the ensemble. It maps directly to the EC50: log₁₀(EC50) ↔ θ₀/(RT ln 10). The classic EC50 is a mean threshold free energy.
- **σ** (curve steepness; the CND's "spread") = the *standard deviation of activation free energies*. A steep, switch-like response is a thermodynamically **homogeneous** ensemble; a shallow one is heterogeneous.
- **Symmetry** of the log-dose curve = symmetry of the Gaussian threshold distribution — a direct consequence of the max-entropy argument, not a coincidence.

This is the third face of the duality. The CND is statistical (a Gaussian CDF), mechanistic (an ensemble of switches), **and thermodynamic (a distribution over activation free energies).**

---

## Why this is more than reinterpretation: three testable predictions

A reframing earns its place only if it predicts something a plain fit does not. The thermodynamic reading makes at least three predictions, each aligned with tools already in the collaborating labs.

**P1 — Single-cell threshold variance sets population steepness.**
σ is claimed to be the standard deviation of activation free energies. This is directly measurable: single-cell live imaging (e.g., FRET reporters of Akt/insulin-signalling activation) gives the distribution of per-cell activation thresholds. The prediction is quantitative and parameter-free after calibration:

  σ_population(fit to bulk curve) = SD(single-cell activation free energies).

If bulk dose–response steepness can be *predicted* from single-cell threshold heterogeneity — with no free parameters — the thermodynamic origin of the CND is supported. [Wang lab FRET data is the natural test bed.]

**P2 — A van 't Hoff temperature signature.**
Because the true axis is μ/RT, changing temperature rescales the curve in a specific way. Plotted against ln(c), the midpoint and width should shift according to the temperature dependence of θ₀ (van 't Hoff) and of RT, respectively. A purely statistical CND fit has no reason to obey this; the thermodynamic model predicts it. Measuring a dose–response family at several temperatures cleanly separates the two hypotheses.

**P3 — Non-equilibrium drive leaves three separable fingerprints on the curve.**
This is where the free-energy reading meets non-equilibrium thermodynamics and driving-force/flux descriptors for metabolic networks [Guo et al., *Trends Biotechnol.* 2026]. Living switches are held out of equilibrium by ATP hydrolysis. Solving minimal driven cycles (Box 1) shows that the drive A = Δμ_ATP does not simply "skew the CND"; it acts on the dose–response in three distinct, individually testable ways:

- *Existence and amplitude.* In a covalent (kinase–phosphatase) switch there is **no dose–response at equilibrium** — a catalyst cannot move an equilibrium — and the response amplitude grows with the drive (∝ e^{A/RT} − 1 at small drive). The curve is itself a non-equilibrium object.
- *Threshold shift.* A two-state driven switch keeps the symmetric CND shape but **rigidly shifts its midpoint**: θ_eff = θ − χ·A, where χ is the fraction of turnover routed through the driven arc.
- *Skew.* Symmetry breaks only when the switch has internal structure (≥ 3 states). The **drive-dependent part of the skew**, Δskew(A) = skew(A) − skew(0), is **linear in A near equilibrium**. Multi-state switches also carry a *structural* skew already at equilibrium, so it is the drive-dependence — not the absolute skew — that is the clean non-equilibrium signature.

Two consequences sharpen the prediction. Because dissipation is quadratic in the drive near equilibrium (Φ ∝ A²) while these deviations are linear in A, the departures from the symmetric CND scale as the **square root** of the dissipated free energy, not linearly in it — correcting the naïve "deviation ∝ dissipation" intuition. And because ensemble heterogeneity dilutes the observable skew (as σ⁻³), the signature is clearest in **sharp, homogeneous, switch-like readouts**.

The experiment this suggests is not to read an absolute asymmetry but to **modulate the drive** — the cellular energy charge [ATP]/[ADP][Pi] — and watch the curve move: threshold and skew should both shift linearly in A. The drive-dependent, antisymmetric part of a CND fit's residual then estimates how far from equilibrium the module runs — a label-free readout that ties the holistic dose–response theory to metabolic driving-force analysis, and (once positive feedback is added) to bistability and hysteresis, where the loop area equals the free energy dissipated per cycle.

---

## Box 1: What non-equilibrium drive does to the dose–response

Minimal driven cycles, solved exactly, turn the intuition "drive skews the curve" into three separable results (A = Δμ_ATP is the drive; β = 1/RT; u = μ − θ).

- **Two-state switch (exact).** Ligand tilt plus an ATP-driven arc give a response that is a *rigidly shifted* symmetric logistic, R(u) = σ(β(u − u*)), with threshold shift θ_eff = θ − χ·A + O(A²), χ = ω_K/(ω_K+ω_P). The shape is unchanged: **no skew.** The cycle current is J ∝ sinh(βA/2), so dissipation Φ = A·J ∝ A² near equilibrium and **peaks at the EC50**.
- **Covalent push–pull switch.** At A = 0 the ON fraction is ligand-independent (a catalyst cannot move an equilibrium): **the dose–response exists only because of dissipation**, with amplitude ∝ e^{βA} − 1.
- **Three-state (or saturated) switch.** Reflection symmetry is protected by structural symmetry and broken by internal structure. The **drive-dependent skew increment** Δskew(A) is zero at A = 0 and **linear in A** at leading order (perturbation argument confirmed numerically).
- **Scaling.** Deviations (threshold, skew) ∝ A; dissipation ∝ A² ⇒ **deviation ∝ √Φ** near equilibrium. Observable skew is diluted by ensemble width as σ⁻³.

*Upshot:* the drive-dependence of threshold and skew — accessed by modulating the energy charge — is the clean, identifiable non-equilibrium signature, and inverts to an estimate of A/RT.

---

## A computational program in Julia

The theory is only useful if it is computable and falsifiable at scale. The proposed engine extends the existing coupled-enzyme/thermodynamic simulation stack (TwoEnzymeSim) into an ensemble, non-equilibrium regime. Julia is the right substrate: composable differential-equation and probabilistic-programming ecosystems, native units, and GPU-ready ensemble simulation.

**Stack.**
- `Catalyst.jl` + `DifferentialEquations.jl` — mechanistic reaction networks with reversible, thermodynamically consistent kinetics (rate constants constrained by the Haldane/Wegscheider relations so that every simulated network respects ΔG).
- `Unitful.jl` — carry free-energy units explicitly; the μ = μ° + RT ln c mapping is enforced, not assumed.
- `EnsembleProblem` — simulate populations of switches with distributed activation free energies; recover R(μ) and check convergence to the CND.
- Non-equilibrium module — add ATP-driven cycles; compute the entropy-production rate / dissipated free energy per cycle using the thermodynamic-flux descriptor; quantify the induced dose–response asymmetry.
- `Turing.jl` (or GP surrogate + Bayesian optimization, as in prior work) — fit CND vs. thermodynamic-threshold models to data, with model comparison, under thermodynamic feasibility constraints on the parameter space.

**Computational experiments.**
1. *Emergence.* Show that ensembles of thermodynamically consistent switches with Gaussian activation free energies reproduce the CND, and that σ_curve = SD(θ). Sensitivity analysis over threshold distributions (Gaussian vs. skewed vs. bimodal) to map when the CND holds and when it fails.
2. *Recovery / P1.* Given a simulated (or real) single-cell threshold distribution, predict the bulk curve with no free parameters; quantify prediction error.
3. *Non-equilibrium / P3.* Sweep the drive A. Verify the threshold shift θ_eff = θ − χA (two-state), the drive-gated amplitude ∝ e^{βA}−1 (covalent switch), and the linear-in-A skew increment (three-state); confirm Δskew ∝ √Φ near equilibrium; build and test the residual→A estimator. The closed forms of Box 1 are the ground truth.
4. *Data.* Fit to public insulin / Akt dose–response and, if available, single-cell FRET datasets; report CND-vs-thermodynamic model evidence and the recovered θ₀, σ in free-energy units.

**Deliverable:** an open Julia package (`ThermoDoseResponse.jl` or a module of TwoEnzymeSim) that takes a dose–response dataset and returns activation-free-energy parameters, a non-equilibrium asymmetry index, and a CND-vs-thermodynamic model comparison — a reusable analysis tool, not just a paper.

---

## Figure concept (single main figure, 4 panels)

- **(A)** The axis identity: same data, three stacked x-axes — dose, log-dose, and chemical potential μ (Eq. 1–2) — visually collapsing "log-dose" onto free energy.
- **(B)** Ensemble → CND: a Gaussian distribution of activation free energies p(θ) (top) integrating to the sigmoid R(μ) (bottom), with θ₀ and σ annotated as mean and SD of activation free energy.
- **(C)** P1 test: single-cell threshold histogram (measured) overlaid with the σ inferred from the bulk curve — prediction vs. observation.
- **(D)** P3: dose–response curves at increasing drive A, showing the midpoint shifting (θ_eff = θ − χA) and the skew increment growing linearly in A, with two insets — dissipation Φ ∝ A² peaking at the EC50, and Δskew vs √Φ collapsing onto a line.

---

## Box: Outstanding questions

- When is p(θ) Gaussian, and when not? Which biological modules have skewed or multimodal activation-free-energy distributions, and do their dose–response curves deviate from the CND in the predicted way?
- Can the *drive-dependence* of threshold and skew (P3) serve as a label-free readout of how far a signalling pathway operates from equilibrium — and does that distance change in disease (e.g., insulin resistance as a collapse of the driving-force landscape)?
- Does the free-energy reading unify Hill (equilibrium, cooperative), CND (heterogeneous threshold), and MDF-based pathway design under one coordinate?
- At the organism scale, does the same μ-axis logic explain log-dose pharmacology (therapeutic windows, EC50 shifts) in thermodynamic terms?

---

## Concluding remarks

The logarithm in "log-dose" has been treated as a convenience. We argue it is a confession: biology has been plotting free energy all along. Reading the dose–response axis as chemical potential turns the recently established CND law from an elegant statistical description into a mechanistic, thermodynamic theory with parameters that are activation free energies, predictions testable by single-cell imaging and temperature, and — through non-equilibrium drive — a bridge to the thermodynamics of metabolic flux and bistable switching. The same coordinate that makes uphill pathway thermodynamics "downhill" in design also straightens the dose–response curve into a Gaussian. Adopting free energy as the native axis of quantitative biology may be the smallest change of variables with the largest unifying payoff.

---

## References to gather (placeholders — fill exact citations)

1. Wang G. *A more holistic view of the logarithmic dose–response curve offers greater insights into insulin responses.* J Biol Chem 2025;301(1):108037. (doi:10.1016/j.jbc.2024.108037) — anchor paper (CND / mechanistic–statistical duality).
2. Guo J, Wang J, Hong Y, Xu P. *Make uphill thermodynamics downhill in pathway design.* Trends Biotechnol (invited, TIBTECH-D-26-00086) — your own driving-force/MDF framing.
3. Noor E, et al. — max–min driving force (MDF) / thermodynamic pathway analysis.
4. Beard DA, Qian H. — non-equilibrium thermodynamics of biochemical networks; entropy production.
5. Standard references on Hill function limitations, ultrasensitivity, and single-cell dose–response heterogeneity.
6. Wang G, et al. — FRET live-cell imaging of Akt/insulin signalling dynamics (single-cell threshold data source for P1).
7. Bistability/hysteresis and dissipated free energy per cycle (link to P3).
8. Goldbeter A, Koshland DE. — zero-order ultrasensitivity (covalent-modification switch; Box 1).
9. Hill TL / Qian H. — stochastic thermodynamics of biochemical cycles; local detailed balance (Box 1).
10. Onsager L. — linear response (J ∝ A near equilibrium; Box 1 scaling).
11. [Internal] Guo J. *P3 — nonequilibrium drive and the dose–response curve: minimal driven-cycle derivation* (companion note; source of Box 1). To become Supplementary Material.

*(Verify every DOI and author list before submission; the bracketed authorship and journal choice are proposals, not commitments. Box 1 results R1–R4 are derived and numerically verified in the companion note.)*
