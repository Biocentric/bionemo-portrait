#!/usr/bin/env python3
"""
boltz2_pgx.py — Stage 4 of bionemo-portrait (PGx, the upgrade over plan 1).

For each actionable PharmCAT star-allele × drug pair, co-fold the enzyme + drug
with Boltz-2 (open MIT weights, ~11 GB structure / ~8 GB affinity — fits 16 GB in
bf16) and read its BINDING-AFFINITY head for the reference vs star-allele enzyme.
This yields a *quantitative* "affinity shifted?" signal plus a pose — a stronger,
more legible rationale than docking alone.

STRICTLY illustrative: this visualises an *already-reported* PharmCAT/CPIC call.
It is never independent dosing advice (see docs/ethics.md).

Constructing the true variant-enzyme sequence needs the allele-defining residues;
when the PharmCAT input does not supply a `variant_sequence` for the diplotype,
the variant arm is reported as `not_modelled` rather than guessed.

Writes: <gene>_<drug>/{wt,var}_complex.pdb (+ boltz raw) and affinity.tsv.
`--mock` produces synthetic affinities (no GPU).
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


def load_pharmcat(path):
    if not path or not os.path.exists(path) or os.path.getsize(path) == 0:
        return {}
    try:
        with open(path) as fh:
            return json.load(fh)
    except (ValueError, OSError) as e:
        sys.stderr.write(f"[boltz2] could not parse PharmCAT {path}: {e}\n")
        return {}


def uniprot_seq(gene):
    try:
        import requests
        q = (f"https://rest.uniprot.org/uniprotkb/search?query=gene:{gene}+AND+"
             f"organism_id:9606+AND+reviewed:true&fields=sequence&format=json&size=1")
        r = requests.get(q, timeout=30)
        r.raise_for_status()
        res = r.json().get("results", [])
        return res[0]["sequence"]["value"] if res else None
    except Exception as e:
        sys.stderr.write(f"[boltz2] UniProt fetch failed for {gene}: {e}\n")
        return None


def run_boltz(seq, smiles, outdir, tag):
    """Run `boltz predict` on a protein+ligand complex; return affinity dict."""
    os.makedirs(outdir, exist_ok=True)
    yaml_path = os.path.join(outdir, f"{tag}.yaml")
    with open(yaml_path, "w") as fh:
        fh.write(
            "version: 1\nsequences:\n"
            f"  - protein:\n      id: A\n      sequence: {seq}\n"
            f"  - ligand:\n      id: B\n      smiles: '{smiles}'\n"
            "properties:\n  - affinity:\n      binder: B\n")
    cmd = ["boltz", "predict", yaml_path, "--out_dir", outdir,
           "--use_msa_server", "--override"]
    subprocess.run(cmd, check=True)
    # Boltz writes affinity_<name>.json under predictions/
    aff = {}
    for root, _dirs, files in os.walk(outdir):
        for f in files:
            if f.startswith("affinity") and f.endswith(".json"):
                with open(os.path.join(root, f)) as jh:
                    aff = json.load(jh)
    return aff


def mock_affinity(gene, drug, seq, arm):
    key = f"{gene}:{drug}:{arm}:{seq[:16] if seq else ''}"
    h = int(hashlib.sha1(key.encode()).hexdigest(), 16) % 1000 / 1000.0
    # pIC50-like value; variant arm nudged to illustrate a shift.
    base = 6.0 + 2.0 * h
    return {"affinity_pred_value": round(base - (0.8 if arm == "var" else 0.0), 3),
            "affinity_probability_binary": round(0.4 + 0.5 * h, 3)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pharmcat", required=True)
    ap.add_argument("--ligands", default=None, help="optional TSV: drug\\tsmiles")
    ap.add_argument("--mock", action="store_true")
    args = ap.parse_args()

    data = load_pharmcat(args.pharmcat)
    genes = data.get("genes", {})
    ligands = dict(data.get("ligands", {}))
    if args.ligands and os.path.exists(args.ligands):
        for line in open(args.ligands):
            if "\t" in line:
                d, s = line.rstrip("\n").split("\t")[:2]
                ligands.setdefault(d, s)

    root = "pgx"
    os.makedirs(root, exist_ok=True)
    rows = []
    for gene, ginfo in genes.items():
        diplotype = ginfo.get("diplotype", ".")
        phenotype = ginfo.get("phenotype", ".")
        wt_seq = ginfo.get("sequence") or (None if args.mock else uniprot_seq(gene))
        var_seq = ginfo.get("variant_sequence")   # only if PharmCAT input supplies it
        for drug in ginfo.get("drugs", []):
            smiles = ligands.get(drug)
            if not smiles and not args.mock:
                rows.append(dict(gene=gene, drug=drug, diplotype=diplotype,
                                 phenotype=phenotype, note="no_ligand_smiles"))
                continue
            outdir = os.path.join(root, f"{clean(gene)}_{clean(drug)}")
            os.makedirs(outdir, exist_ok=True)

            if args.mock:
                wt_aff = mock_affinity(gene, drug, wt_seq or gene, "wt")
                var_aff = mock_affinity(gene, drug, var_seq or wt_seq or gene, "var")
                open(os.path.join(outdir, "wt_complex.pdb"), "w").write(
                    "REMARK mock Boltz-2 WT complex\nEND\n")
                open(os.path.join(outdir, "var_complex.pdb"), "w").write(
                    "REMARK mock Boltz-2 variant complex\nEND\n")
            else:
                wt_aff = run_boltz(wt_seq, smiles, os.path.join(outdir, "wt"), "wt") if wt_seq else {}
                var_aff = run_boltz(var_seq, smiles, os.path.join(outdir, "var"), "var") if var_seq else {}

            wt_val = wt_aff.get("affinity_pred_value")
            var_val = var_aff.get("affinity_pred_value")
            shift = (round(var_val - wt_val, 3) if (wt_val is not None and var_val is not None)
                     else None)
            rows.append(dict(
                gene=gene, drug=drug, diplotype=diplotype, phenotype=phenotype,
                wt_affinity=wt_val, var_affinity=var_val, affinity_shift=shift,
                binding_altered=("not_modelled" if shift is None
                                 else ("yes" if abs(shift) >= 0.5 else "no")),
                complex_dir=outdir,
                model=("mock-boltz2-surrogate-1" if args.mock else "boltz2-open"),
                note=("variant_sequence_not_supplied" if var_val is None else ""),
            ))

    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(root, "affinity.tsv"), sep="\t", index=False)
    print(f"boltz2_pgx: {len(out)} gene-drug pairs; "
          f"model={'mock' if args.mock else 'boltz2-open'}")


if __name__ == "__main__":
    main()
