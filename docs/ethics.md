# bionemo-portrait: Ethics, Privacy & Limitations

This pipeline inherits GenomePortrait's framing — **recreational / educational,
not clinical** — and the AI layer *raises* the stakes (it produces novel
predictions about a real person), so the guardrails are stronger, not weaker.

## Privacy — the decisive design choice

A personal genome is the most identifying data a person has. This pipeline is
built so **nothing leaves the box**:

- The BioNeMo hosted API (`build.nvidia.com`) is **never** used for real data.
- All models run from **local open weights** on the local GPU. On the 16 GB card
  the open-weights route is *also* the only route that fits — the privacy
  property and the hardware constraint point the same way.
- Intermediate sequences, windows, and structures stay inside the same trust
  boundary as the rest of the pipeline. No raw personal sequence is logged to any
  external telemetry.

## Non-diagnostic framing

- Every score is **research-grade hypothesis generation**, never diagnosis or
  treatment guidance. The report says so on every section.
- **VUS triage**: surfacing that a model *disagrees* with a benign classification
  is a prompt for curiosity / professional follow-up — **not** a reclassification.
- **PGx** is the most sensitive module: the structural/affinity outputs illustrate
  an *already-reported* PharmCAT/CPIC call and must never read as independent
  dosing advice.

## Known limitations (stated plainly)

- Foundation-model scores are probabilistic and **miscalibrate on rare contexts**;
  a confident score is not a correct one.
- Structure-prediction confidence (pLDDT) is **not** functional truth — a
  well-folded mutant can still be functionally dead, and vice-versa.
- Evo 2 captures **sequence likelihood**, not mechanism per se; a low-likelihood
  variant is a *flag*, not an explanation.
- The variant-enzyme sequence used for PGx co-folding is a **simplification**
  unless the allele-defining residues are supplied; the pipeline reports
  `not_modelled` rather than guessing.
- Generative/optional outputs (DiffDock poses, any design demo) are
  **demonstrations**, with no claim of therapeutic relevance.
- Coverage is uneven: models are stronger on well-studied genes/regions and weaker
  on novel / low-complexity / disordered targets. Per-call confidence is reported
  so users can weight accordingly.

## Calibration before interpretation

A model score earns interpretive language only after its error rate is known:

- **Evo 2**: calibrate on ClinVar Pathogenic vs Benign (held-out), the BRCA1 SGE
  functional map, and ProteinGym DMS. Reproduce the published ~90 % BRCA1 sanity
  check before trusting other loci.
- **ΔpLDDT**: calibrate against ProteinGym stability/fitness DMS and ClinVar
  missense P/B; map to verdict bands empirically.
- **Consensus**: fit the Evo 2 + dbNSFP blend on ClinVar P/B with train/test
  separation; always show the components.

## Governance

- The model + version behind every score is recorded (`pipeline_info/software_versions.yml`).
- The whole AI layer is **opt-in** (this is a separate pipeline; within
  GenomePortrait it is gated behind `--with_bionemo`).
- Personal predictions are not aggregated or re-shared; the output stays with the
  individual, exactly as the base portrait does.

## One-line summary

**Public data in, calibrated and version-pinned scores out, self-hosted for
privacy, every prediction wrapped in the same non-clinical, hypothesis-only
framing as the rest of GenomePortrait.**
