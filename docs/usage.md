# bionemo-portrait: Usage

## Introduction

`bionemo-portrait` is a companion pipeline to
[GenomePortrait](https://github.com/Biocentric/genomeportrait). It consumes the
annotated variant outputs of a personal-WGS run and adds an AI molecular-mechanism
layer, running open-weight foundation models **directly** on a single RTX 5070 Ti
(16 GB). It does **not** re-call variants — point it at an existing GenomePortrait
result set.

## Samplesheet input

Provide a CSV with `--input`:

```bash
--input '[path to samplesheet.csv]'
```

### Columns

| Column | Required | Description |
|--------|:--------:|-------------|
| `sample` | ✅ | Unique sample name (becomes `meta.id`). No spaces. |
| `vcf` | ✅ | GenomePortrait annotated SNV/indel VCF (`.vcf` or `.vcf.gz`) from `annotation/<sample>/`. Must carry VEP CSQ + gnomAD AF + ClinVar + dbNSFP INFO fields. |
| `vcf_tbi` | | Tabix index for the VCF (built if absent when `--run_norm`). |
| `pharmcat` | | PharmCAT star-allele report (JSON or TSV) for the PGx stage. |
| `prs_dir` | | GenomePortrait `polygenic/<sample>` directory (PRS weights) for PRS-driver selection. |

Example:

```csv
sample,vcf,pharmcat
JANE,results/annotation/JANE/JANE.vep.vcf.gz,results/pharmacogenomics/JANE/JANE.pharmcat.json
JOHN,results/annotation/JOHN/JOHN.vep.vcf.gz,
```

Multiple rows are processed **serially** on the single GPU (one heavy model
resident at a time). This is fine for personal genomes (hours, not a cohort
service).

## Reference

```bash
--fasta /data/ref/GRCh38.fa      # reuse GenomePortrait's cached copy
--fai   /data/ref/GRCh38.fa.fai  # optional; built with samtools faidx if omitted
```

## Running

```bash
nextflow run Biocentric/bionemo-portrait \
    -profile singularity \
    --input samplesheet.csv \
    --fasta GRCh38.fa \
    --outdir results
```

### Profiles

| Profile | Use |
|---------|-----|
| `singularity` / `apptainer` | **Recommended** engine. GPU stages get `--nv`. |
| `docker` | Fallback engine (GPU stages get `--gpus all`). |
| `hephaestus` | The real deployment box (1× RTX 5070 Ti, 40-thread Xeon, 141 GB RAM). |
| `test` | Full DAG in **mock** mode (no GPU, no weights) — CI / smoke test. |
| `test_full` | A genuine end-to-end run with the real models. |

Combine engine + intent, e.g. `-profile test,singularity` or
`-profile test_full,hephaestus`.

### Stage selection

The v1 core (Evo 2 + ESMFold) is on by default; the rest are opt-in:

```bash
--run_evo2       true    # Stage 1 (centerpiece)
--run_structure  true    # Stage 2 (ESMFold)
--run_colabfold  false   # Stage 3 (accurate-fold escalation)
--run_pgx        false   # Stage 4 (Boltz-2 affinity)
--run_diffdock   false   # Stage 5 (DiffDock cross-check)
```

### The mock mode

Every model stage ships a deterministic, GPU-free surrogate. `--mock` (or
`-profile test`) runs the whole pipeline without CUDA or model weights — for CI,
for validating a config change, or for demoing the report. Mock scores are
**not** real predictions and are labelled as such in the report.

## Container image cache

The pipeline does not pin the Singularity image cache into the repo. Set
`NXF_SINGULARITY_CACHEDIR` to a shared location so pulled images are reused
across checkouts and runs:

```bash
export NXF_SINGULARITY_CACHEDIR=/data/singularity_cache
```

## GPU images

The GPU stages need locally built `.sif` images (the NIMs don't fit 16 GB). Build
them once on the deployment box:

```bash
cd containers && ./build.sh
```

then pass `--sif_dir /path/to/containers` (defaults to the repo's `containers/`).
See [`containers/README.md`](../containers/README.md).

## Prioritisation gate

You cannot Evo-2-score millions of variants. The gate (config-driven, auditable)
keeps the union of: all ClinVar-listed variants, rare functional variants
(gnomAD AF < `--gnomad_af_rare`), predicted LoF (VEP HIGH), curated panels
(ACMG SF, PharmCAT core, PRS drivers), and non-coding variants near panel genes.
Typical yield 10³–10⁴ per genome. Tune everything in
[`conf/prioritisation.config`](../conf/prioritisation.config).

## Resuming and caching

Standard Nextflow `-resume` works. Model calls are content-addressed by
`sha256(model+version+input)` conceptually; in practice re-runs against a frozen
GenomePortrait `results/` re-score almost nothing thanks to Nextflow's task cache.

## Core Nextflow arguments

`-profile`, `-resume`, `-c custom.config` behave as in any nf-core pipeline.
Do not use `-c` to set pipeline params (use `--param value` or a `-params-file`).
