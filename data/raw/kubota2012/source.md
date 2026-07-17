# kubota2012 — insulin→AKT kinetic model (BioModels)

**Provenance for experiment 04.** The model file is **fetched, not committed** (see License).

| field | value |
|---|---|
| BioModels ID | `MODEL1204060000` (Kubota2012_InsulinAction_AKTpathway) |
| file | `MODEL1204060000_url.xml` (SBML L2V4, 30015 bytes) |
| download URL | https://www.ebi.ac.uk/biomodels/model/download/MODEL1204060000?filename=MODEL1204060000_url.xml |
| SHA-256 | `599ea1aab4a9253508711028265d20980a25cb2116c3eba94a14c074b20f808b` |
| retrieved | 2026-07-18 |
| curation status | **NON-CURATED** |
| paper | Kubota et al. 2012, *Mol. Cell* 46(6):820–832, "Temporal Coding of Insulin Action through Multiplexing of the AKT Pathway." (verify DOI/PMID before citing) |

## License — read before redistributing

The BioModels API returns **no explicit license** for this **non-curated** entry. BioModels'
general terms place *curated* models under CC0, but that does not automatically extend to
non-curated submissions. **Therefore this file is treated as FETCH-ONLY: it is not committed
to or redistributed from this repository.** Run `fetch.sh` to obtain it locally; the checksum
is verified against `SHA256SUMS`. Re-check the terms on BioModels before any redistribution.

## Model structure (for experiment 04)

- 23 species, 24 reactions, mass-action-style kinetics with per-reaction local parameters.
- **Input (dose):** `insulin` — a local parameter appearing in reactions `insulin_IR_complex`
  and `insulin_p2IR_complex` (drives IR phosphorylation).
- **Output (response):** `pAKT` (produced by `AKT_phosphorylation`, downstream of p1IR).
- Downstream readouts also present: pGSK3b, pmTOR, pS6K, pFOX01, G6Pase.

## Use here

Experiment 04 sweeps `insulin` and integrates to steady state, reading pAKT to build a
dose–response curve, then fits the **CND vs skew-CND** models (`inference.jl`). The curve is
**model-derived (SIMULATED)** output of a published mechanism, not experimental data — labelled
as such wherever it appears (CLAUDE.md §8 golden rule).
