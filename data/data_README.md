# data/ — public data sources for ThermoDoseResponse

Catalog of **public** dose–response data usable to fit and test the theory (see `docs/theory.md`).
No in-hand data is used. Every entry lists **license**, **availability**, **what it gives us**, and
**caveats**. Licenses marked *(verify)* were read from search snippets and must be re-checked on the
source's own terms page before any file is committed or redistributed.

> **Golden rules (from CLAUDE.md §8)**
> 1. Public data only. Record provenance + license for every file in a per-dataset `source.md`.
> 2. If a license forbids redistribution, **do not commit the data** — commit a `fetch.jl`/`fetch.sh`
>    script + a SHA-256 checksum instead.
> 3. Label every number that reaches a figure as **public-data-derived**, **simulated**, or **conjectured**.
> 4. Combining EC50/IC50 across sources and assays is a known noise source — see Caveats.

## Folder layout

```
data/
├── README.md                 # this file
├── raw/
│   └── <source>_<year>/
│       ├── source.md         # URL, accession, license, date pulled, assay/readout/cell line/T
│       ├── fetch.jl|sh       # if data is not redistributable
│       ├── <files>.csv       # only if the license permits committing
│       └── SHA256SUMS
└── processed/
    └── <source>_<year>/       # tidy long-format tables: dose, response, unit, replicate, meta
```

Minimum metadata to record per curve (needed for the theory): **ligand + unit**, **readout**
(e.g. pAKT-Ser473 %), **cell line / tissue**, **temperature**, **time point**, **replicate**,
and **is it dose (concentration) or log-dose**.

---

## A. Curated pharmacology databases (aggregate potency; some full curves)

These give large numbers of EC50/pEC50 values and, in places, raw concentration–response points.
Best for breadth, cross-checking EC50 ↔ θ₀ (Eq. 3.5), and building priors.

### A1. IUPHAR/BPS Guide to PHARMACOLOGY (GtoPdb)
- **What:** expert-curated ligand–target interactions with quantitative potency (pEC50/pKd etc.);
  bulk downloads (CSV) + REST API + full SQL dumps.
- **License:** open; permits **commercial and non-commercial reuse with attribution** *(verify exact
  CC/ODC label on the download page)*.
- **Availability:** free, programmatic. https://www.guidetopharmacology.org (Downloads / REST API).
- **Use here:** insulin-receptor / AKT-pathway ligand potencies; EC50 distribution priors.
- **Caveat:** mostly *summary* potency, not full per-point curves.

### A2. ChEMBL
- **What:** ~large-scale abstracted bioactivities (IC50/EC50/Ki…), some deposited dose–response.
- **License:** **CC BY-SA 3.0 Unported** (confirmed). *Share-alike*: adaptations must be redistributed
  under the same license. Some property columns come from commercial software — respect those terms.
- **Availability:** free; downloads + API; `chembl-downloader` (PyPI) for reproducible pulls.
  https://www.ebi.ac.uk/chembl/
- **Use here:** insulin/INSR/AKT-related potencies at scale; cross-source EC50 sanity checks.
- **Caveat:** share-alike is contagious — anything we redistribute mixing ChEMBL inherits SA.

### A3. PubChem BioAssay
- **What:** deposited bioassays, including confirmatory dose–response endpoints.
- **License:** generally **free of copyright / public-domain-like (US NIH/NCBI)**; individual
  depositor records may carry their own terms *(verify per assay)*.
- **Availability:** free; downloads + API (PUG-REST). https://pubchem.ncbi.nlm.nih.gov/
- **Use here:** additional dose–response endpoints; supplement to A1/A2.
- **Caveat:** heterogeneous assay quality; must filter by readout/target.

---

## B. Primary dose–response datasets from open papers (full curves — most valuable for fitting)

Full concentration–response and temporal data from insulin/AKT systems biology, several under CC BY.
These are the **best fit for M4** because they carry actual per-point curves with metadata.

### B1. Kuroda-lab insulin–AKT series (Univ. Tokyo / Kyushu) — **primary target for M4**
- **Papers & data:**
  - Kubota et al. 2012, *Mol. Cell* — *Temporal coding of insulin action through multiplexing of the
    AKT pathway* (AKT dose/temporal responses; model in **BioModels** `MODEL1204060000`).
  - Noguchi et al. 2013, *Mol. Syst. Biol.* 9:664 — selective control of glycolysis/gluconeogenesis
    by insulin patterns. **Open access, CC BY** (confirmed) → data reuse with attribution.
  - Sano et al. 2016, *Sci. Signal.* — selective control of up/down-regulated genes by **temporal
    patterns and doses of insulin** (dose axis explicit).
  - Kawata et al. 2018, *iScience* 7:212 — trans-omic responses to induced/basal insulin.
- **License:** per-paper — **verify each** (MSB 2013 = CC BY; Mol Cell / Sci Signal supplements may be
  under publisher terms → fetch, don't redistribute unless CC).
- **Availability:** journal supplements; models via **BioModels** (models under **CC0**).
- **Use here:** AKT (and downstream) dose–response curves vs. insulin → fit CND vs. thermodynamic-
  threshold; EC50 ↔ θ₀. Kinetic models give parameter priors and a nonequilibrium testbed.

### B2. Kubota et al. 2012, *J. Biol. Chem.* — amplification & demultiplexing in insulin-regulated AKT
- **What:** pSer473-AKT and substrate (AS160, GSK3) **dose–response curves** in 3T3-L1 adipocytes;
  ED50 values from fits.
- **License:** *(verify — ASBMB/JBC; many JBC papers are open)*.
- **Availability:** article + figures/supplement. PMID 22207758.
- **Use here:** clean bulk pAKT dose–response for the core fit; substrate-level curves for consistency.

### B3. Humphrey et al. 2013, *Cell Metab.* — Dynamic Adipocyte Phosphoproteome (Akt→mTORC2)
- **What:** insulin-responsive phosphoproteome (37,248 sites), ~15% insulin-regulated; dose/time info.
- **License:** *(verify — Cell Press; likely publisher terms, not CC)* → **fetch, don't redistribute**.
- **Availability:** paper + supplementary tables; PMID via PMC3690479.
- **Use here:** breadth of insulin-regulated readouts beyond AKT-Ser473 (heterogeneity of thresholds).

---

## C. Systematic signaling-response & model resources

### C1. HMS LINCS — pAKT/pERK across cell lines and ligand doses (Niepel et al. 2014)
- **What:** pAKT and pERK fold-change to **2 doses × 14 ligands × 36 breast-cancer lines × 4 times**;
  also large dose–response metric datasets for kinase inhibitors.
- **License:** freely available for research use; exact terms on the **Terms of Use** page *(verify;
  HMS LINCS data commonly CC BY 4.0, metadata CC0)*.
- **Availability:** free; per-dataset pages + API. https://lincs.hms.harvard.edu/data/
- **Use here:** cross-cell-line heterogeneity of pAKT response; only 2 doses per ligand, so more a
  heterogeneity/robustness check than a full curve.

### C2. BioModels
- **What:** curated kinetic models (incl. Kubota2012 insulin-AKT) with parameters.
- **License:** curated models distributed under **CC0** (confirmed generally; verify per model).
- **Availability:** free; SBML download + API. https://www.biomodels.org/
- **Use here:** parameter priors, mechanistic scaffolds for `kinetics.jl`, and a nonequilibrium testbed
  for P3 (drive an existing insulin-AKT model out of equilibrium).

---

## D. Gaps / what is NOT freely available

- **Single-cell activation-threshold distributions** (the strongest form of **P1**): scarce in public
  form. Population/bulk curves are plentiful (Sections A–C); per-cell threshold *distributions* are not.
  → P1 is first demonstrated on **synthetic** ensembles; a partial public single-cell check may be
  possible from FRET/imaging papers (e.g. Kuroda-lab single-cell S6K imaging), but definitive P1
  needs collaborator (Wang-lab) FRET data. **State this limitation wherever P1 appears.**
- **Temperature series** of the same dose–response (needed for **P2**, van 't Hoff): rarely reported.
  → P2 stands as a model prediction unless a suitable public temperature series is found.

---

## Fit-for-purpose mapping (source → experiment)

| Experiment | Primary sources | Role |
|---|---|---|
| M4 bulk fit (CND vs thermo-threshold) | **B1, B2** (full curves); A1–A3 (EC50 priors) | main quantitative fit |
| 01 emergence (σ = SD θ; when CND fails) | simulation; B/C for realistic parameter ranges | mostly synthetic |
| 02 / P1 (threshold → bulk, no free params) | **synthetic**; partial single-cell if found (D) | proof-of-concept; validation deferred |
| 03 / P3 (drive → asymmetry scaling) | **C2/B1 models** driven out of equilibrium; simulation | conjecture to derive + simulate |
| P2 (temperature signature) | public temperature series *if available* (D) | prediction; likely future work |

---

## Caveats (read before fitting)

- **Cross-source potency noise:** combining IC50/EC50 from different labs/assays introduces significant
  noise (Landrum & Riniker, *J. Chem. Inf. Model.* 2024). Prefer within-study curves for fitting;
  use cross-source values only for priors/sanity checks.
- **Readout ≠ occupancy:** pAKT-Ser473 %, substrate phosphorylation, and gene readouts are downstream
  of receptor occupancy; each has its own effective threshold. Keep readout explicit in metadata.
- **Assay/units:** normalize dose to molar and record the standard state; the μ↔log-dose map (Eq. 2.2)
  needs a defined c°. Note whether the paper's axis is dose or log-dose.
- **Ideal-activity assumption (A1 in theory):** high-concentration or crowded conditions break a ≈ c.

## Pre-download checklist

- [ ] Re-read the source's license page; record the exact license string in `source.md`.
- [ ] Confirm redistribution vs. fetch-only; if fetch-only, add `fetch.*` + `SHA256SUMS`.
- [ ] Capture full metadata (ligand, unit, readout, cell line, temperature, time, replicate).
- [ ] Tag the dataset's role: fit / prior / heterogeneity-check / model-scaffold.
- [ ] Note whether the x-axis is dose or log-dose.

*(All licenses marked (verify) must be confirmed on the source before committing or redistributing.)*
