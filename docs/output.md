# bionemo-portrait: Output

All outputs land under `<outdir>/bionemo/<sample>/`. Paths are stable — the report
builder and any downstream tooling rely on them.

```
results/bionemo/<sample>/
├── candidates.tsv              # every parsed candidate variant + annotations
├── candidates.parquet          # same, written only when pyarrow is available
├── prioritised.tsv             # the gate's selection fed to Evo 2
├── background.tsv              # common variants → per-genome neutral null
├── prioritisation_summary.json # selection breakdown by rule
├── evo2/
│   ├── variant_scores.tsv
│   ├── vus_triage.tsv
│   └── noncoding_spotlight.tsv
├── structure/
│   ├── <gene>_<hgvsp>/wt.pdb
│   ├── <gene>_<hgvsp>/mut.pdb
│   └── structure_impact.tsv
├── colabfold/                  # only with --run_colabfold
├── pgx/                        # only with --run_pgx
│   ├── <gene>_<drug>/{wt,var}_complex.*
│   └── affinity.tsv
├── docking/                    # only with --run_diffdock
│   ├── <gene>_<drug>/diffdock_rank1.sdf
│   └── docking.tsv
├── consensus.tsv
└── bionemo_report.html
```

## Stage 1 — Evo 2 (`evo2/`)

**`variant_scores.tsv`** — one row per prioritised variant:

| Column | Meaning |
|--------|---------|
| `evo2_delta` | `mean_LL(ALT) − mean_LL(REF)` over the variant window. Strongly **negative → predicted deleterious**. |
| `evo2_z` | Δ as a z-score against the per-genome common-variant null. |
| `evo2_disruptive_pct` | "more disruptive than X % of common variants". |
| `evo2_model` | model + version tag (reproducibility). |

**`vus_triage.tsv`** — ClinVar `Uncertain`/`Conflicting` variants ranked by Evo 2
confidence of disruption. *The* headline view: where the databases are silent but
the model is not. Framed strictly as hypothesis generation.

**`noncoding_spotlight.tsv`** — rare promoter/UTR/splice-region/intronic variants,
ranked by Evo 2 Δ. The view conventional predictors can't make.

## Stage 2/3 — Structure (`structure/`, `colabfold/`)

**`structure_impact.tsv`** — per missense variant: `wt_plddt_local`,
`mut_plddt_local`, `delta_plddt` (around the mutated residue), `burial_neighbours`
(CA neighbours within ~10 Å), and a `verdict` band
(`likely_destabilising` / `possibly_destabilising` / `uncertain_or_tolerated`).
WT is fetched from the AlphaFold DB; only the mutant is folded. PDBs are under
`<gene>_<hgvsp>/`. **pLDDT confidence is not functional truth.**

## Stage 4/5 — PGx (`pgx/`)

**`affinity.tsv`** — per PharmCAT star-allele × drug pair: `wt_affinity`,
`var_affinity`, `affinity_shift`, and a `binding_altered` (yes/no/not_modelled)
flag from Boltz-2's affinity head. With `--run_diffdock`, `docking/docking.tsv`
adds blind-pose confidences (its own directory, so it cannot collide with the
Boltz-2 `pgx/` outputs). **Illustrative only** — this visualises an already-reported
PharmCAT/CPIC call, never independent dosing advice.

## Consensus (`consensus.tsv`)

Evo 2 fused with the dbNSFP scores GenomePortrait already carries (AlphaMissense,
REVEL, CADD, SIFT, PolyPhen) into a transparent per-variant `consensus_score` and
`consensus_call`. **Every component is kept** so you can see when models diverge,
and a `disagreement` column flags the interesting cases (e.g. "ClinVar benign but
models deleterious", "Evo 2 vs AlphaMissense divergent").

## Report (`bionemo_report.html`)

A self-contained (no external assets, works offline) "AI Mechanism Layer"
supplement: run summary, VUS triage, non-coding spotlight, consensus with
disagreements, structural impact, and PGx affinity — all wrapped in the
non-clinical disclaimer. Open it directly, or inject the fragment into the
GenomePortrait report.

## Pipeline info (`<outdir>/pipeline_info/`)

Nextflow execution report/timeline/trace/DAG, plus `software_versions.yml`
recording the model+version behind every score (an AI score is only reproducible
if the model version is fixed).
