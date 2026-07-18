#!/usr/bin/env python3
"""
diffdock_run.py — Stage 5 of bionemo-portrait (optional blind-pose cross-check).

Blind docking of PGx drugs into the enzyme pocket with DiffDock (<10 GB / complex;
control VRAM with --batch). A cross-check on the Boltz-2 poses from Stage 4 — not
a replacement for its quantitative affinity. Off by default.

NB: DiffDock's pinned env (torch 2.0/2.1, cu117/118) will NOT run on sm_120 — the
container must be rebuilt on torch>=2.7 + cu128 (see containers/diffdock/).

Writes: docking/<gene>_<drug>/diffdock_rank1.sdf and docking/docking.tsv.
(Reads the Boltz-2 enzyme complexes from --structure-dir, staged as pgx/.)
`--mock` produces placeholder poses (no GPU).
"""
import argparse
import hashlib
import json
import os
import re
import subprocess
import sys

import pandas as pd


def clean(s):
    return re.sub(r"[^A-Za-z0-9._-]", "_", str(s))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pharmcat", required=True)
    ap.add_argument("--structure-dir", default="pgx", help="dir with <gene>_<drug>/wt_complex.pdb")
    ap.add_argument("--batch", type=int, default=8)
    ap.add_argument("--mock", action="store_true")
    args = ap.parse_args()

    if not os.path.exists(args.pharmcat) or os.path.getsize(args.pharmcat) == 0:
        os.makedirs("docking", exist_ok=True)
        pd.DataFrame().to_csv("docking/docking.tsv", sep="\t", index=False)
        sys.exit(0)
    try:
        data = json.load(open(args.pharmcat))
    except ValueError:
        os.makedirs("docking", exist_ok=True)
        pd.DataFrame().to_csv("docking/docking.tsv", sep="\t", index=False)
        sys.exit(0)
    genes = data.get("genes", {})
    ligands = dict(data.get("ligands", {}))

    root = "docking"
    os.makedirs(root, exist_ok=True)
    rows = []
    for gene, ginfo in genes.items():
        for drug in ginfo.get("drugs", []):
            smiles = ligands.get(drug)
            outdir = os.path.join(root, f"{clean(gene)}_{clean(drug)}")
            os.makedirs(outdir, exist_ok=True)
            if args.mock or not smiles:
                key = f"{gene}:{drug}"
                conf = round(int(hashlib.sha1(key.encode()).hexdigest(), 16) % 1000 / 1000.0 * 2 - 1, 3)
                open(os.path.join(outdir, "diffdock_rank1.sdf"), "w").write(
                    f"mock-diffdock\n\n  0  0  0  0  0  0  0  0  0  0999 V2000\nM  END\n$$$$\n")
                rows.append(dict(gene=gene, drug=drug, diffdock_confidence=conf,
                                 pose="diffdock_rank1.sdf",
                                 model=("mock-diffdock-surrogate-1" if args.mock else "no_ligand")))
                continue
            # Real DiffDock inference (rebuilt for sm_120).
            protein = os.path.join(args.structure_dir, outdir, "wt_complex.pdb")
            cmd = ["python", "-m", "inference", "--protein_path", protein,
                   "--ligand", smiles, "--out_dir", outdir,
                   "--batch_size", str(args.batch), "--samples_per_complex", "10"]
            try:
                subprocess.run(cmd, check=True)
                rows.append(dict(gene=gene, drug=drug, pose="rank1.sdf", model="diffdock"))
            except Exception as e:
                rows.append(dict(gene=gene, drug=drug, note=f"diffdock_failed:{e}",
                                 model="diffdock"))

    pd.DataFrame(rows).to_csv(os.path.join(root, "docking.tsv"), sep="\t", index=False)
    print(f"diffdock_run: {len(rows)} poses; model={'mock' if args.mock else 'diffdock'}")


if __name__ == "__main__":
    main()
