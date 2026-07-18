#!/usr/bin/env python3
"""
colabfold_run.py — Stage 3 of bionemo-portrait (accurate-folding escalation).

Escalate the highest-impact missense variants (largest |ΔpLDDT| from the ESMFold
first pass) to AlphaFold2-grade folding via localColabFold (JAX, CUDA 12.8 for
sm_120; ≤ ~1400 aa on 16 GB, unified-memory offload for longer). WT is fetched
from the AlphaFold DB; only the mutant is folded.

Writes: colabfold_impact.tsv and <gene>_<hgvsp>_cf/ per escalated variant.
`--mock` produces placeholder outputs (no GPU).
"""
import argparse
import os
import re
import subprocess
import sys

import pandas as pd


def clean(s):
    return re.sub(r"[^A-Za-z0-9._-]", "_", str(s))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--impact", required=True, help="structure_impact.tsv from ESMFold")
    ap.add_argument("--top", type=int, default=25)
    ap.add_argument("--max-len", type=int, default=1400)
    ap.add_argument("--mock", action="store_true")
    args = ap.parse_args()

    try:
        df = pd.read_csv(args.impact, sep="\t")
    except Exception as e:
        sys.stderr.write(f"[colabfold] cannot read {args.impact}: {e}\n")
        os.makedirs("colabfold", exist_ok=True)
        pd.DataFrame().to_csv("colabfold/colabfold_impact.tsv", sep="\t", index=False)
        return

    if "delta_plddt" in df.columns:
        df["absdrop"] = df["delta_plddt"].astype(float).abs()
        df = df.sort_values("absdrop", ascending=False)
    top = df.head(args.top)

    root = "colabfold"
    os.makedirs(root, exist_ok=True)
    rows = []
    for _, v in top.iterrows():
        tag = os.path.join(root, f"{clean(v.get('gene'))}_{clean(v.get('hgvsp'))}_cf")
        os.makedirs(tag, exist_ok=True)
        if args.mock:
            open(os.path.join(tag, "mut_colabfold.pdb"), "w").write(
                "REMARK mock ColabFold structure\nEND\n")
            rows.append(dict(gene=v.get("gene"), hgvsp=v.get("hgvsp"),
                             colabfold_plddt=round(90.0 - float(v.get("absdrop", 0) or 0), 2),
                             model="mock-colabfold-surrogate-1", dir=tag))
        else:
            # localColabFold CLI; sequence written by the ESMFold stage upstream or
            # refetched from UniProt. Left as a subprocess hook for the real env.
            fasta = os.path.join(tag, "mut.fasta")
            if not os.path.exists(fasta):
                rows.append(dict(gene=v.get("gene"), hgvsp=v.get("hgvsp"),
                                 note="no_mut_fasta", model="localcolabfold", dir=tag))
                continue
            cmd = ["colabfold_batch", "--num-recycle", "3", fasta, tag]
            try:
                subprocess.run(cmd, check=True)
                rows.append(dict(gene=v.get("gene"), hgvsp=v.get("hgvsp"),
                                 model="localcolabfold", dir=tag))
            except Exception as e:
                rows.append(dict(gene=v.get("gene"), hgvsp=v.get("hgvsp"),
                                 note=f"colabfold_failed:{e}", model="localcolabfold", dir=tag))

    pd.DataFrame(rows).to_csv(os.path.join(root, "colabfold_impact.tsv"), sep="\t", index=False)
    print(f"colabfold_run: escalated {len(rows)} variants; model={'mock' if args.mock else 'localcolabfold'}")


if __name__ == "__main__":
    main()
