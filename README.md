# Biocentric/bionemo-portrait

**An AI molecular-mechanism layer for [GenomePortrait](https://github.com/Biocentric/genomeportrait),
built to run on a single NVIDIA RTX 5070 Ti (16 GB) — entirely on-device.**

[![Nextflow](https://img.shields.io/badge/nextflow-%E2%89%A523.10.0-23aa62?logo=nextflow)](https://www.nextflow.io/)
[![run with singularity](https://img.shields.io/badge/run%20with-singularity-1d355c)](https://apptainer.org/)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

GenomePortrait turns a personal genome into a catalogue of *variants*. This
companion pipeline turns that into a catalogue of *mechanisms*: every prioritised
variant gets an AI-predicted functional impact (Evo 2), every impactful missense
variant gets a predicted structural consequence (ESMFold / ColabFold), and each
pharmacogenomic star-allele gets a quantitative drug-binding rationale (Boltz-2).

It is the concrete implementation of the
[`genomeportrait-bionemo-rtx5070ti-plan`](../genomeportrait-bionemo-rtx5070ti-plan/README.md):
the BioNeMo **NIM microservices don't fit 16 GB, but the underlying open-weight
models do**, so the pipeline runs the models **directly** (PyTorch/JAX), one at a
time, on one consumer GPU. On this box the open-weights route is also the
privacy-preserving route — **nothing leaves the machine.**

> ⚠️ **Research-grade, non-clinical.** GenomePortrait is recreational/educational,
> not diagnostic. Every AI annotation here is hypothesis generation, never
> diagnosis or dosing advice. See [`docs/ethics.md`](docs/ethics.md).

---

## Pipeline

The companion consumes a GenomePortrait annotated VCF (+ optional PharmCAT) and
runs a **sequential single-GPU schedule** — 16 GB holds exactly one heavy model,
so stages load → run → unload in turn (each a separate process, so VRAM is freed).

```
samplesheet ─► ingest ─► prioritisation gate ─► ┌─────────── one GPU model at a time ───────────┐
 (VCF, PGx)    (parse)   (10³–10⁴ variants)      │ 1 Evo2 7B VEP   → variant_scores + VUS triage  │
                                                 │ 2 ESMFold       → WT-vs-mutant ΔpLDDT          │
                                                 │ 3 ColabFold*    → accurate-fold escalation     │
                                                 │ 4 Boltz-2*      → PGx binding affinity          │
                                                 │ 5 DiffDock*     → blind-pose cross-check        │
                                                 └───────────────────────────────────────────────┘
                                                        │  * optional (off by default)
                                       consensus fusion (Evo2 + dbNSFP) ─► bionemo_report.html
```

| Stage | Tool | Runs from | Fits 16 GB |
|------:|------|-----------|:----------:|
| 1 | **Evo 2 7B** (bf16, Vortex) | open weights, direct | ✅ 13.8 GB |
| 2 | **ESMFold** (fp16 stem) | HuggingFace, direct | ✅ ~6 GB |
| 3 | **ColabFold** (AlphaFold2) | localColabFold, direct | ✅ ~16 GB |
| 4 | **Boltz-2** (co-fold + affinity) | open MIT weights, direct | ✅ ~11 GB |
| 5 | **DiffDock** | rebuilt for sm_120, direct | ✅ <10 GB |

The recommended **v1 core is stages 1 + 2** (Evo 2 VEP + ESMFold structure); PRS
top-driver mechanism rides on top for free. Stages 3–5 are opt-in.

---

## Quick start

### 1. Smoke test (no GPU, no weights — runs anywhere)

Every model stage has a deterministic `--mock` surrogate, so the whole DAG runs
on a laptop in seconds to prove the wiring:

```bash
nextflow run Biocentric/bionemo-portrait -profile test,singularity --outdir results_test
# or -profile test,docker
```

### 2. A real run on hephaestus (the RTX 5070 Ti box)

```bash
# one-time: build the GPU images (see containers/README.md)
cd containers && ./build.sh && cd ..

nextflow run Biocentric/bionemo-portrait \
    -profile hephaestus \
    --input samplesheet.csv \
    --fasta /data/ref/GRCh38.fa \
    --sif_dir "$PWD/containers" \
    --run_pgx --outdir results
```

### Samplesheet

```csv
sample,vcf,pharmcat
JANE,results/annotation/JANE/JANE.vep.vcf.gz,results/pharmacogenomics/JANE/JANE.pharmcat.json
```

`vcf` is GenomePortrait's annotated SNV/indel VCF (VEP + gnomAD v4 + ClinVar +
dbNSFP). `pharmcat` is optional (only needed for the PGx stage). Full column
reference in [`docs/usage.md`](docs/usage.md).

---

## Outputs

```
results/bionemo/<sample>/
├── candidates.tsv              # parsed candidate variants (+ .parquet if pyarrow)
├── prioritised.tsv             # the gate's selection (+ background.tsv, summary.json)
├── evo2/
│   ├── variant_scores.tsv      # Evo 2 Δ log-likelihood, z-score, percentile
│   ├── vus_triage.tsv          # ClinVar VUS ranked by Evo 2 disagreement
│   └── noncoding_spotlight.tsv # rare regulatory/splice variants (Evo 2's edge)
├── structure/
│   ├── <gene>_<hgvsp>/{wt,mut}.pdb
│   └── structure_impact.tsv    # ΔpLDDT, burial, verdict
├── pgx/                        # Boltz-2 affinity.tsv + complexes (if --run_pgx)
├── consensus.tsv               # Evo 2 fused with dbNSFP, disagreements surfaced
└── bionemo_report.html         # the self-contained "AI Mechanism Layer" supplement
```

See [`docs/output.md`](docs/output.md) for the full contract.

---

## Key parameters

| Param | Default | Meaning |
|-------|---------|---------|
| `--input` / `--fasta` / `--outdir` | — | samplesheet, GRCh38, output dir |
| `--run_evo2` / `--run_structure` | `true` | the v1 core (stages 1 + 2) |
| `--run_colabfold` / `--run_pgx` / `--run_diffdock` | `false` | opt-in stages 3/4/5 |
| `--window_bp` | `4096` | Evo 2 ±window (±4 kb ≈ 8k tokens) |
| `--max_variants` | `20000` | hard cap the prioritisation gate feeds Evo 2 |
| `--evo2_model` | `evo2_7b_base` | the only Evo 2 size that fits 16 GB |
| `--mock` | `false` | GPU-free surrogate for every model stage |
| `--sif_dir` | `containers/` | where the built GPU `*.sif` live |

Prioritisation thresholds live in [`conf/prioritisation.config`](conf/prioritisation.config).

---

## Design notes

- **Companion, not in-tree.** GenomePortrait stays pure and deterministic; the AI
  layer is a separate, cacheable, independently re-runnable pipeline that consumes
  its published `results/`.
- **Singularity-first.** CPU tools use public biocontainers; GPU tools are local
  `.sif` built from the `containers/*.def` recipes. Docker is only the *bootstrap
  source* for the CUDA base (no Singularity-native CUDA base exists).
- **sm_120 discipline.** CUDA 12.8, the `cu128` PyTorch wheel, and FlashAttention
  built for arch 12.0 — the recurring "no kernel image is available" trap avoided
  by construction. See [`containers/README.md`](containers/README.md).
- **Calibrated, version-pinned, opt-in.** Model versions are recorded per run;
  scores are meant to be calibrated on ClinVar P/B + ProteinGym before earning
  interpretive language (plan doc 06).

## Credits & citation

Built by **Biocentric** on top of the ArcInstitute Evo 2, Meta ESMFold, ColabFold,
Boltz-2, and DiffDock open models. See [`CITATIONS.md`](CITATIONS.md).
