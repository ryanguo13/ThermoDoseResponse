# ThermoDoseResponse

**A thermodynamic foundation for the logarithmic dose–response curve — and the Julia package that tests it.**

The dose–response axis that biology always plots against, log(dose), is a disguised **chemical-potential
(free-energy) axis**. Read that way, the cumulative-normal (CND) dose–response law is the **distribution
of molecular activation free energies** across an ensemble of switches. This project develops that idea
into (1) an Opinion paper extending G. Wang's CND theory with nonequilibrium thermodynamics, and (2) an
open Julia package that infers activation-free-energy parameters and a nonequilibrium asymmetry index
from dose–response data.

> **Status: M1–M4 implemented.** The unit-safe axis + CND core (M1), ensemble→CND emergence (M2),
> nonequilibrium driven cycles + P3 asymmetry (M3), and Bayesian CND-vs-skew-CND inference with a
> public-model-derived insulin→AKT data fit (M4) are all in place — with **84 passing physics/stat
> invariants** and four reproducible experiment figures. See the roadmap below.

## The idea in three lines

- μ = μ° + RT·ln(c) ⇒ log₁₀(dose) = (μ − μ°)/(RT·ln10): **log-dose *is* chemical potential.**
- A population of switches with Gaussian activation-free-energy thresholds gives a **CND** response;
  its midpoint is the mean activation free energy (↔ log EC50), its width is the threshold heterogeneity.
- **Novel part (P3):** nonequilibrium drive shifts the threshold and *skews* the curve; the
  drive-dependent skew is the nonequilibrium signature. Derived from minimal driven cycles
  ([`docs/P3_nonequilibrium_derivation.md`](docs/P3_nonequilibrium_derivation.md), R1–R4), simulated
  in experiment 03, and — as a skew parameter ε — inferred from data in experiment 04.

Full derivations and the symbol table: [`docs/theory.md`](docs/theory.md).

## What the package does

- Convert between dose, log-dose, and chemical potential with explicit units (`Unitful`).
- Simulate ensembles of **thermodynamically consistent** switches (`Catalyst` + `DifferentialEquations`);
  show the CND emerging and map when it fails.
- Fit **CND vs. thermodynamic-threshold** models and compare them (`Turing`, full Bayesian).
- Add ATP-driven cycles, compute entropy production, and quantify the nonequilibrium asymmetry index.
- Return, for a given dataset: activation-free-energy parameters (θ₀, σ_θ), an asymmetry index, and a
  model comparison.

## Results (reproducible figures)

Each experiment runs from one seeded script (Julia writes result tables; Python renders the figure):

- **experiment 01** — Gaussian-threshold ensemble → CND; σ_curve = SD(θ); when the CND holds vs. fails.
- **experiment 02** — **P1**: single-cell thresholds predict the bulk curve with *no free parameters*
  (the σ_curve posterior brackets SD(θ)).
- **experiment 03** — **P3**: driven cycles → threshold shift, dissipation peaked at the midpoint, and
  the drive-dependent skew (R1–R4).
- **experiment 04** — CND vs. skew-CND on a public-model-derived insulin→AKT curve (Kubota2012 /
  BioModels): the curve is significantly **skewed** (ε ≈ −0.73, 95% CI excludes 0; WAIC favors the
  skew-CND by ~23) — a P3 signature surfacing in a published mechanism.

Every reported number is labelled **public-data-derived** / **public-model-derived** / **simulated** /
**conjectured**.

## Repository layout

```
src/           thermodynamics + models (chempotential, kinetics, ensemble, cnd, nonequilibrium, asymmetry, inference)
experiments/   01 emergence · 02 recovery (P1) · 03 nonequilibrium (P3) · 04 data fit
data/          raw (with provenance) + processed; public data only
docs/          theory.md and derivations
test/          physics invariants tested first
paper/         (optional) Opinion draft
```

## Roadmap — M0–M4 complete

- **M0** ✅ scaffold: package, pinned deps, docs, test skeleton
- **M1** ✅ chemical-potential axis + CND core, with tests
- **M2** ✅ ensemble → CND emergence; when the CND holds vs. fails *(foundational figure)*
- **M3** ✅ nonequilibrium module (R1–R4) + P3 asymmetry index *(novel contribution)*
- **M4** ✅ Bayesian CND-vs-skew-CND inference; public-model-derived insulin→AKT fit

## Data policy

Public data only — no in-hand datasets. Every file in `data/raw/` carries provenance and license; data
that cannot be redistributed is fetched by script + checksum, not committed. Single-cell threshold data
(needed for the strongest form of prediction P1) is scarce publicly, so P1 is first shown on synthetic
ensembles, with definitive validation deferred to collaborator FRET data. Every reported number is
labelled **public-data-derived**, **simulated**, or **conjectured**.

## Getting started

```julia
using Pkg; Pkg.activate("."); Pkg.instantiate()
using ThermoDoseResponse, Unitful
rtln10(298.15u"K")                                  # ≈ 5.71 kJ/mol per decade
ec50_to_theta0(1e-9u"mol/L"; μ0 = -20.0u"kJ/mol")   # EC50 → mean activation free energy θ₀
```

Run the tests, a fast vital-signs check, or an experiment:

```sh
julia --project=. -e 'using Pkg; Pkg.test()'         # 84 physics/stat invariants
./script/quick.fish                                  # fast M1–M4 sanity check (see script/README.md)
julia --project=. experiments/01_emergence/run.jl    # Julia writes result tables →
uv run python experiments/01_emergence/plot.py       # → Python renders the figure
```

Figures are produced in Python (a `uv`-managed env), not in Julia. Experiment 04 first needs the
public model: `sh data/raw/kubota2012/fetch.sh` (checksum-verified; the model itself is not
redistributed — see [`data/raw/kubota2012/source.md`](data/raw/kubota2012/source.md)).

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
