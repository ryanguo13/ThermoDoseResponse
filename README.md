# ThermoDoseResponse

**A thermodynamic foundation for the logarithmic dose–response curve — and the Julia package that tests it.**

The dose–response axis that biology always plots against, log(dose), is a disguised **chemical-potential
(free-energy) axis**. Read that way, the cumulative-normal (CND) dose–response law is the **distribution
of molecular activation free energies** across an ensemble of switches. This project develops that idea
into (1) an Opinion paper extending G. Wang's CND theory with nonequilibrium thermodynamics, and (2) an
open Julia package that infers activation-free-energy parameters and a nonequilibrium asymmetry index
from dose–response data.

> **Status: planning / scaffolding (M0).** No scientific code is written yet. This repo currently holds
> the specification (`CLAUDE.md`), the theory reference (`docs/theory.md`), and this README. Code begins
> after the M0 scaffold is confirmed.

## The idea in three lines

- μ = μ° + RT·ln(c) ⇒ log₁₀(dose) = (μ − μ°)/(RT·ln10): **log-dose *is* chemical potential.**
- A population of switches with Gaussian activation-free-energy thresholds gives a **CND** response;
  its midpoint is the mean activation free energy (↔ log EC50), its width is the threshold heterogeneity.
- **Novel part:** nonequilibrium drive skews the curve away from the symmetric CND by an amount set by
  dissipated free energy — turning fit residuals into a nonequilibrium measurement (this is a
  conjecture we aim to derive and simulate).

Full derivations and the symbol table: [`docs/theory.md`](docs/theory.md).

## What the package will do

- Convert between dose, log-dose, and chemical potential with explicit units (`Unitful`).
- Simulate ensembles of **thermodynamically consistent** switches (`Catalyst` + `DifferentialEquations`);
  show the CND emerging and map when it fails.
- Fit **CND vs. thermodynamic-threshold** models and compare them (`Turing`, full Bayesian).
- Add ATP-driven cycles, compute entropy production, and quantify the nonequilibrium asymmetry index.
- Return, for a given dataset: activation-free-energy parameters (θ₀, σ_θ), an asymmetry index, and a
  model comparison.

## Repository layout (target)

```
src/           thermodynamics + models (chempotential, kinetics, ensemble, cnd, nonequilibrium, asymmetry, inference)
experiments/   01 emergence · 02 recovery (P1) · 03 nonequilibrium (P3) · 04 data fit
data/          raw (with provenance) + processed; public data only
docs/          theory.md and derivations
test/          physics invariants tested first
paper/         (optional) Opinion draft
```

## Roadmap

- **M0** scaffold: package, pinned deps, docs, test skeleton *(current)*
- **M1** chemical-potential axis + CND core, with tests
- **M2** ensemble → CND emergence; when the CND holds vs. fails *(foundational figure)*
- **M3** nonequilibrium module + dissipation↔asymmetry scaling *(novel contribution)*
- **M4** fit public insulin/Akt data; CND-vs-thermodynamic model comparison

## Data policy

Public data only — no in-hand datasets. Every file in `data/raw/` carries provenance and license; data
that cannot be redistributed is fetched by script + checksum, not committed. Single-cell threshold data
(needed for the strongest form of prediction P1) is scarce publicly, so P1 is first shown on synthetic
ensembles, with definitive validation deferred to collaborator FRET data. Every reported number is
labelled **public-data-derived**, **simulated**, or **conjectured**.

## Getting started

Not runnable yet (M0). Once the package exists:

```julia
# placeholder — commands will be filled in at M1
using Pkg; Pkg.activate("."); Pkg.instantiate()
using ThermoDoseResponse
```

## Contributing / working conventions

Thermodynamic consistency (Wegscheider/Haldane) is a **tested invariant**, units are explicit,
experiments are reproducible from one seeded script, and nothing is fabricated. See `CLAUDE.md` for the
full working rules and the ordered first tasks.

## Citation / anchors

Extends the CND dose–response law (Wang, *J Biol Chem* 2025) and the driving-force pathway-design
framing (Guo et al., *Trends Biotechnol.*, invited). See `docs/theory.md` §7 for anchor references —
verify all citations before use.

## License

TBD.
