# CLAUDE.md — ThermoDoseResponse

> Seed context for Claude Code. This is a **planning/spec** file. Do **not** write implementation
> code until the roadmap step M0 is confirmed. When you do write code, keep it thermodynamically
> consistent, unit-tested, and reproducible. Never fabricate data, citations, or results.

---

## 1. What this project is

A research project with two coupled deliverables:

1. **Paper** — an Opinion/Forum article (target: *Trends in Biotechnology*) arguing that the
   dose–response curve's logarithmic axis *is* a chemical-potential (free-energy) axis, and that
   the cumulative-normal-distribution (CND) dose–response law is the distribution of molecular
   **activation free energies** across an ensemble of switches. This extends G. Wang's CND theory
   (JBC 2024) with **nonequilibrium** thermodynamics. (Draft lives outside this repo for now.)

2. **Julia package** `ThermoDoseResponse.jl` — the computational engine that makes the theory
   falsifiable: it simulates ensembles of thermodynamically consistent switches, fits CND vs.
   thermodynamic-threshold models, and quantifies departures from symmetry under nonequilibrium
   drive.

Everything the package produces must be able to appear in, and be defended in, the paper.

## 2. The theory in one page (so code decisions are grounded)

- **Axis identity.** For a ligand at activity a ≈ c: μ = μ° + RT·ln(c). So
  log₁₀(c) = (μ − μ°) / (RT·ln 10). "Log-dose" is chemical potential in units of RT.
  *Code must never conflate log-dose and μ without the RT·ln10 factor and explicit units.*

- **Ensemble → CND.** A population of switches, each ON when local μ exceeds its activation
  free-energy threshold θ, gives response R(μ) = P(θ < μ). If p(θ) = N(θ₀, σ²) then
  R(μ) = Φ((μ−θ₀)/σ) = CND. Interpretation:
  - θ₀ = mean activation free energy ↔ log(EC50)
  - σ = SD of activation free energies (steepness ⇔ thermodynamic homogeneity)

- **Three testable predictions the package must be able to probe:**
  - **P1** σ (from bulk curve) = SD(single-cell activation free energies). Parameter-free after calibration.
    *Data caveat: no in-hand data; public single-cell threshold datasets are scarce, so P1 is
    demonstrated as (a) a synthetic proof-of-concept and (b) fit to whatever public single-cell
    data exists. Full validation needs collaborator (Wang lab) FRET data — flag this as future work.*
  - **P2** van 't Hoff temperature rescaling of the curve (true axis is μ/RT).
  - **P3** *(novel, our contribution)* nonequilibrium drive skews the threshold distribution;
    departure from the symmetric CND scales with entropy production / dissipated free energy per
    cycle. Residuals of a CND fit become a nonequilibrium measurement.

- **Known soft spots (be honest in code comments and paper):** why p(θ) is Gaussian (CLT/max-entropy
  argument — needs boundary mapping: when does it fail?); the P3 scaling law is currently a
  **conjecture** to be derived from a concrete ATP-driven cycle, not assumed.

## 3. Target repository structure (to be created at M0)

```
<repo>/
├── CLAUDE.md                 # this file
├── README.md
├── Project.toml              # pinned deps
├── Manifest.toml             # committed for reproducibility
├── src/
│   ├── ThermoDoseResponse.jl # top module
│   ├── chempotential.jl      # μ = μ° + RT ln c, unit-safe (Unitful)
│   ├── kinetics.jl           # reversible kinetics constrained by Wegscheider/Haldane (Catalyst)
│   ├── ensemble.jl           # populations of switches, threshold distributions
│   ├── cnd.jl                # CND model + fitting
│   ├── nonequilibrium.jl     # ATP-driven cycles, entropy production, dissipation
│   ├── asymmetry.jl          # P3 nonequilibrium asymmetry index
│   └── inference.jl          # CND vs thermodynamic-threshold model comparison (GP-BO / Turing)
├── experiments/
│   ├── 01_emergence/         # ensemble → CND; σ = SD(θ); when CND holds vs fails
│   ├── 02_recovery_P1/       # single-cell thresholds → predict bulk curve (no free params)
│   ├── 03_nonequilibrium_P3/ # sweep drive → asymmetry vs dissipation scaling law
│   └── 04_data_fit/          # fit to insulin / Akt dose–response data
├── data/
│   ├── raw/                  # never edited by code; provenance in README
│   └── processed/
├── test/
│   └── runtests.jl           # physics invariants tested FIRST
└── docs/
    └── theory.md             # derivations, symbol table, assumptions
```

## 4. Roadmap / milestones

- **M0 — Scaffold (do first, no science code).** Init Julia package, `Project.toml` with pinned
  deps, empty module + placeholder files matching the tree above, `test/runtests.jl` skeleton,
  `docs/theory.md` with the symbol table. Confirm the "Decisions to lock" below before M1.
- **M1 — Core axis + CND.** `chempotential.jl` (unit-safe μ↔log-dose) and `cnd.jl` (CND model,
  fit, EC50↔θ₀ mapping). Tests: axis identity to machine precision; CND fit recovers known params.
- **M2 — Emergence (experiment 01).** `ensemble.jl` + thermodynamically consistent `kinetics.jl`.
  Show Gaussian-threshold ensemble → CND and σ_curve = SD(θ). Map when CND holds vs. fails
  (Gaussian / skewed / bimodal thresholds). *This is the foundational figure.*
- **M3 — Nonequilibrium (experiment 03).** `nonequilibrium.jl` + `asymmetry.jl`. Sweep drive
  ΔG_drive; show CND → asymmetric transition; establish the dissipation↔asymmetry scaling (P3).
  *This is the novel contribution.*
- **M4 — Data + inference (experiments 02, 04).** `inference.jl`; model comparison on
  insulin/Akt (and FRET single-cell if available). Package polish, docs, README.

## 5. Stack (locked)

- Julia ≥ 1.10 (LTS ok; this repo currently pins 1.13.0-rc1, see Manifest). Deps: `Catalyst`,
  `DifferentialEquations`, `Unitful`, `Distributions`,
  **`Turing`** (locked — full Bayesian inference and CND-vs-thermodynamic model comparison),
  `Test`. Commit `Manifest.toml`.
- **Figures are produced in Python** via a uv-managed env (see §7), *not* in Julia — Julia writes
  result tables and Python renders the paper figures. (Supersedes an earlier `CairoMakie` note.)
- Reuse patterns/utilities from `TwoEnzymeSim` where sensible; note any code lifted from it.

## 6. Coding conventions / invariants (non-negotiable)

- **Thermodynamic consistency is a tested invariant.** Any reaction network must satisfy
  Wegscheider/Haldane relations; add a test that fails loudly if rate constants violate detailed
  balance at the specified ΔG. No network reaches an experiment script untested.
- **Units are explicit.** Free energies carry units; the RT·ln10 factor is never hard-coded away.
- **Reproducibility.** Every experiment runs from one script with a fixed RNG seed and writes
  figures/results to its own folder. `Manifest.toml` committed.
- **No fabrication.** No invented datasets, parameters, DOIs, or "representative" numbers. Placeholders
  are clearly labelled `TODO`/`PLACEHOLDER`.
- **Separate proven / simulated / conjectured** in comments and docstrings (esp. P3).
- Prefer pure functions; keep physics in `src/`, orchestration in `experiments/`.

## 7. Decisions (locked)

- [x] **Julia package** (not a bare project) — for reuse and testing.
- [x] Inference: **Turing** (full Bayesian). GP-BO dropped for this project.
- [x] Plotting: Using Python to plot with a scientific paper setup, Python must be set using uv env. 
- [x] Data: **public only** — no in-hand data. See Section 9 for the public-data strategy and the
      P1 caveat (single-cell threshold data is scarce → synthetic proof-of-concept + collaborator
      data as future work).
- [ ] Paper draft location — still open; default: keep the draft outside this repo for now
      (move to `paper/` later if desired). Non-blocking.

## 8. Data strategy (public-only)

- **M4 bulk fits:** use public insulin/Akt and pharmacology dose–response data (e.g., curated
  pharmacology/receptor databases, published supplementary datasets). Record exact provenance and
  license for every file in `data/raw/` via a `data/README.md`. Never commit data whose license
  forbids redistribution — store a fetch script + checksum instead.
- **P1 (single-cell):** primary demonstration is **synthetic** (simulate a known threshold
  distribution, recover σ, predict the bulk curve). If any public single-cell dose–response data
  is found, use it as a secondary check. State plainly that definitive P1 validation requires
  collaborator FRET data — this is future work, not a current claim.
- **P2/P3:** rely on simulation for the mechanism; use public temperature-series or driven-system
  data only if genuinely available, otherwise present as model predictions to be tested.
- Golden rule: label every number as **public-data-derived**, **simulated**, or **conjectured**.

## 9. First tasks for Claude Code (M0 only — do not go past this without confirmation)

1. Initialize the Julia package and directory tree in Section 3 (empty/stub files, no science logic).
2. Create `Project.toml` with the deps in Section 5, resolve, and commit `Manifest.toml`.
3. `docs/theory.md` and `README.md` are **already provided** by the author — place them and keep them
   in sync as the code evolves; do not overwrite without asking.
4. Write `test/runtests.jl` skeleton with named-but-pending tests for: axis identity, CND round-trip,
   Wegscheider consistency. (Tests can be `@test_skip` stubs at M0.)
5. Stop and report the scaffold for confirmation before starting M1.
