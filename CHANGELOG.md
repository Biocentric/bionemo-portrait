# Biocentric/bionemo-portrait: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/).

## v0.1.0 — 2026-07-14

Initial release. Implements the
[`genomeportrait-bionemo-rtx5070ti-plan`](../genomeportrait-bionemo-rtx5070ti-plan/README.md):
an AI molecular-mechanism layer for GenomePortrait, running open-weight models
directly on a single RTX 5070 Ti (16 GB), serially, on-device.

### Added

- **Stage 0** — VCF ingest/normalise + a config-driven prioritisation gate
  (ClinVar / rare-functional / LoF / curated panels / non-coding-near-panel).
- **Stage 1** — Evo 2 7B zero-shot variant-effect prediction (Vortex, bf16),
  per-genome null calibration, VUS-triage + non-coding-spotlight artifacts.
- **Stage 2** — ESMFold missense folding (mutant folded, WT from AlphaFold DB),
  ΔpLDDT / burial / verdict.
- **Stage 3** — ColabFold escalation for the highest-impact subset (opt-in).
- **Stage 4** — Boltz-2 co-fold + binding affinity for PGx star-alleles (opt-in).
- **Stage 5** — DiffDock blind-pose cross-check (opt-in).
- **Stage 6** — consensus fusion (Evo 2 + dbNSFP, disagreements surfaced) and a
  self-contained HTML report supplement.
- **Containers** — Apptainer/Singularity `.def` recipes for all five GPU models,
  built for consumer Blackwell **sm_120** (CUDA 12.8, `cu128` torch, flash-attn
  arch 12.0). Docker used only as the CUDA-base bootstrap source.
- **Mock mode** — deterministic GPU-free surrogates for every model stage, so the
  full DAG runs anywhere (`-profile test`) for CI / smoke testing.
- nf-core-style structure: `nextflow_schema.json`, samplesheet validation via
  nf-schema, per-module `conf/modules.config` publishing, `hephaestus` profile.

### Notes

- The BioNeMo NIM microservices are intentionally **not** used — they need
  24–48 GB and don't fit the 16 GB card. The open-weights route is both the
  fitting route and the privacy-preserving one.
