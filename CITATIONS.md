# Biocentric/bionemo-portrait: Citations

## Pipeline & framework

- **Nextflow** — Di Tommaso P, et al. *Nextflow enables reproducible computational workflows.* Nat Biotechnol. 2017.
- **nf-core** — Ewels PA, et al. *The nf-core framework for community-curated bioinformatics pipelines.* Nat Biotechnol. 2020.

## Models (run directly from open weights)

- **Evo 2** — Brixi G, et al. *Genome modelling and design across all domains of life with Evo 2.* Nature (2026). [ArcInstitute/evo2](https://github.com/ArcInstitute/evo2)
- **ESMFold / ESM-2** — Lin Z, et al. *Evolutionary-scale prediction of atomic-level protein structure with a language model.* Science (2023). [facebookresearch/esm](https://github.com/facebookresearch/esm)
- **AlphaFold2 / ColabFold** — Jumper J, et al. *Highly accurate protein structure prediction with AlphaFold.* Nature (2021); Mirdita M, et al. *ColabFold: making protein folding accessible to all.* Nat Methods (2022). [YoshitakaMo/localcolabfold](https://github.com/YoshitakaMo/localcolabfold)
- **Boltz-2** — Wohlwend J, et al. *Boltz-2: co-folding + binding affinity* (open MIT). [jwohlwend/boltz](https://github.com/jwohlwend/boltz)
- **DiffDock** — Corso G, et al. *DiffDock: Diffusion Steps, Twists, and Turns for Molecular Docking.* ICLR (2023). [gcorso/DiffDock](https://github.com/gcorso/DiffDock)

## Tools

- **SAMtools / BCFtools / HTSlib** — Danecek P, et al. *Twelve years of SAMtools and BCFtools.* GigaScience (2021).
- **pysam / pandas / numpy** — the pipeline's ingest and scoring glue.

## Public databases relied upon (all open / community)

GRCh38, ClinVar, gnomAD v4, dbNSFP (AlphaMissense, REVEL, CADD, SIFT, PolyPhen),
Ensembl/VEP, UniProt, AlphaFold Protein Structure DB, PDBe/RCSB, ProteinGym,
BRCA1 SGE, PharmGKB/CPIC (via PharmCAT), DrugBank/ChEMBL/PubChem, PGS Catalog,
GTEx, IMGT/HLA, ClinGen dosage map. No proprietary or restricted data is required.

## Upstream

- **GenomePortrait** — [Biocentric/genomeportrait](https://github.com/Biocentric/genomeportrait)
- **NVIDIA BioNeMo / NIM** — the capability catalogue this plan maps onto (models
  are run here from their open checkpoints, not the NIM containers).
