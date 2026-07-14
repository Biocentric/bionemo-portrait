# GPU model containers (Singularity/Apptainer, sm_120)

The five GPU stages run **open-weight models directly** (not the BioNeMo NIMs,
which need 24–48 GB and don't fit the 16 GB RTX 5070 Ti). Each model has its own
image so their dependency pins don't collide (DiffDock's old torch vs Evo 2's new
torch, etc.).

| Image | Stage | Model | ~VRAM |
|-------|-------|-------|------:|
| `evo2.sif`      | 1 | Evo 2 7B (bf16, Vortex) | 13.8 GB |
| `esmfold.sif`   | 2 | ESMFold (fp16 stem)     | ~6 GB |
| `colabfold.sif` | 3 | localColabFold (JAX)    | ~16 GB |
| `boltz2.sif`    | 4 | Boltz-2 (co-fold+affinity) | ~11 GB |
| `diffdock.sif`  | 5 | DiffDock                | <10 GB |

## Why Singularity, and why the `.def` files bootstrap from Docker

The pipeline's runtime engine is **Singularity/Apptainer** everywhere
(`-profile singularity`, GPU stages get `--nv`). The CPU tools pull public
biocontainer images; these GPU images are built locally from the `*.def` files
here. The `.def` files `Bootstrap: docker` from `nvidia/cuda:12.8.0-*` only
because **there is no Singularity-native CUDA base image** — that is the single
"Docker where there's no other option" point in the whole project. The built
artifact is a native `.sif` run under Singularity; Docker is never the runtime.

## Build

On **hephaestus** (has Apptainer + the card):

```bash
cd containers
./build.sh                # all five
./build.sh evo2 esmfold   # a subset
```

Then run the pipeline pointing at them:

```bash
nextflow run Biocentric/bionemo-portrait \
    -profile hephaestus \
    --input samplesheet.csv --fasta /data/ref/GRCh38.fa \
    --sif_dir /path/to/bionemo-portrait/containers \
    --outdir results
```

## The four hard sm_120 rules (all encoded in the `.def` files)

1. Driver ≥ R570 (hephaestus has 580.159.03 — fine).
2. **CUDA 12.8 + the `cu128` PyTorch wheel index**, never default `cu126`.
3. `sm_120 ≠ sm_100` — these images target consumer Blackwell, not datacenter.
4. **FlashAttention built with `TORCH_CUDA_ARCH_LIST=12.0`** (FA2; FA4 unsupported
   on sm_120).

See `../../genomeportrait-bionemo-rtx5070ti-plan/01-hardware-reality.md` for the
sourced rationale behind each rule.
