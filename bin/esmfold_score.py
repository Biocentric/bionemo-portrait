#!/usr/bin/env python3
"""
esmfold_score.py — Stage 2 of bionemo-portrait.

Missense → structure. For every prioritised missense variant:
  * fetch the WILD-TYPE structure from the AlphaFold DB (skip re-folding it), and
  * fold the MUTANT with ESMFold (single-sequence, MSA-free, ~6 GB fp16 stem;
    `set_chunk_size(64)` keeps >~400 aa within 16 GB),
then compare — ΔpLDDT around the mutated residue, and a burial proxy — to turn an
abstract "missense VUS" into a concrete structural hypothesis.

Writes: structure_impact.tsv and <gene>_<hgvsp>/{wt,mut}.pdb per variant.
`--mock` produces deterministic placeholder structures + metrics (no GPU).
"""
import argparse
import hashlib
import math
import os
import re
import sys

import pandas as pd

AA3TO1 = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q",
    "Glu": "E", "Gly": "G", "His": "H", "Ile": "I", "Leu": "L", "Lys": "K",
    "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W",
    "Tyr": "Y", "Val": "V", "Ter": "*",
}


def parse_hgvsp(hgvsp):
    """p.Arg100Gly -> (100, 'R', 'G'); returns None if not a simple missense."""
    if not hgvsp or hgvsp == ".":
        return None
    m = re.search(r"p\.([A-Za-z]{3})(\d+)([A-Za-z]{3})", str(hgvsp))
    if not m:
        return None
    wt, pos, mut = AA3TO1.get(m.group(1)), int(m.group(2)), AA3TO1.get(m.group(3))
    if not wt or not mut or mut == "*":
        return None
    return pos, wt, mut


def clean(name):
    return re.sub(r"[^A-Za-z0-9._-]", "_", str(name))


# ---------------------------------------------------------------------------
# Sequence + WT structure retrieval (real mode)
# ---------------------------------------------------------------------------
def uniprot_for_gene(gene):
    import requests
    q = (f"https://rest.uniprot.org/uniprotkb/search?query=gene:{gene}+AND+"
         f"organism_id:9606+AND+reviewed:true&fields=accession,sequence&format=json&size=1")
    r = requests.get(q, timeout=30)
    r.raise_for_status()
    res = r.json().get("results", [])
    if not res:
        return None, None
    return res[0]["primaryAccession"], res[0]["sequence"]["value"]


def fetch_afdb_pdb(acc):
    import requests
    url = f"https://alphafold.ebi.ac.uk/files/AF-{acc}-F1-model_v4.pdb"
    r = requests.get(url, timeout=60)
    if r.status_code != 200:
        return None
    return r.text


def plddt_from_pdb(pdb_text):
    """Per-residue pLDDT = CA B-factor from an AlphaFold-DB PDB."""
    vals = {}
    for line in pdb_text.splitlines():
        if line.startswith("ATOM") and line[12:16].strip() == "CA":
            resi = int(line[22:26])
            vals[resi] = float(line[60:66])
    return vals


# ---------------------------------------------------------------------------
# Mock structure
# ---------------------------------------------------------------------------
def mock_pdb(seq, plddt_center=None, drop=0.0):
    """A minimal but valid CA-only PDB tracing an alpha helix; B-factor carries
    a synthetic pLDDT that dips around `plddt_center` if `drop` > 0."""
    lines = ["REMARK  bionemo-portrait mock structure"]
    n = min(len(seq), 400)
    for i in range(n):
        ang = math.radians(100.0 * i)
        x, y, z = 2.3 * math.cos(ang), 2.3 * math.sin(ang), 1.5 * i
        b = 85.0
        if plddt_center is not None:
            b = max(20.0, 90.0 - drop * math.exp(-((i + 1 - plddt_center) ** 2) / (2 * 6 ** 2)))
        aa3 = {v: k.upper() for k, v in AA3TO1.items()}.get(seq[i], "GLY")
        lines.append(
            f"ATOM  {i+1:5d}  CA  {aa3:>3} A{i+1:4d}    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00{b:6.2f}           C")
    lines.append("END")
    return "\n".join(lines) + "\n"


def mock_sequence(gene, need_len):
    h = hashlib.sha1(str(gene).encode()).digest()
    aas = "ACDEFGHIKLMNPQRSTVWY"
    L = max(need_len + 40, 160)
    return "".join(aas[h[i % len(h)] % len(aas)] for i in range(L))


# ---------------------------------------------------------------------------
# ESMFold (real mode)
# ---------------------------------------------------------------------------
class ESMFold:
    def __init__(self, chunk, cpu_offload):
        import torch
        from transformers import AutoTokenizer, EsmForProteinFolding
        self.torch = torch
        self.tok = AutoTokenizer.from_pretrained("facebook/esmfold_v1")
        self.model = EsmForProteinFolding.from_pretrained("facebook/esmfold_v1")
        self.model = self.model.cuda().eval()
        self.model.esm = self.model.esm.half()             # fp16 stem ~6 GB
        self.model.trunk.set_chunk_size(chunk)
        if cpu_offload:
            self.model.cpu_offload = True
        self.version = "facebook/esmfold_v1"

    def fold(self, seq):
        import numpy as np
        toks = self.tok([seq], return_tensors="pt", add_special_tokens=False)["input_ids"].cuda()
        with self.torch.no_grad():
            out = self.model(toks)
        pdb = self.model.output_to_pdb(out)[0]
        plddt = out["plddt"][0, :, 1].detach().cpu().numpy()   # CA pLDDT per residue
        return pdb, {i + 1: float(p) for i, p in enumerate(plddt)}


# ---------------------------------------------------------------------------
def local_mean(plddt, center, half=6):
    vals = [plddt[i] for i in range(center - half, center + half + 1) if i in plddt]
    return sum(vals) / len(vals) if vals else float("nan")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--scores", required=True, help="variant_scores.tsv (or prioritised.tsv)")
    ap.add_argument("--pharmcat", default=None)
    ap.add_argument("--chunk", type=int, default=64)
    ap.add_argument("--max-len", type=int, default=1400)
    ap.add_argument("--cpu-offload", action="store_true")
    ap.add_argument("--fetch-wt-afdb", action="store_true")
    ap.add_argument("--mock", action="store_true")
    args = ap.parse_args()

    df = pd.read_csv(args.scores, sep="\t")
    missense = df[df["consequence"].astype(str).str.contains("missense", na=False)].copy()

    # Everything is written under a single `structure/` dir so the Nextflow module
    # can emit one unambiguous output path; published at the sample root this
    # reproduces the documented contract: structure/<gene>_<hgvsp>/{wt,mut}.pdb
    root = "structure"
    os.makedirs(root, exist_ok=True)

    folder = None
    if not args.mock and len(missense):
        folder = ESMFold(args.chunk, args.cpu_offload)
    version = folder.version if folder else "mock-esmfold-surrogate-1"

    rows = []
    for _, v in missense.iterrows():
        parsed = parse_hgvsp(v.get("hgvsp"))
        gene = v.get("gene", "NA")
        if not parsed:
            continue
        pos, wt_aa, mut_aa = parsed
        outdir = os.path.join(root, f"{clean(gene)}_{clean(v.get('hgvsp'))}")
        os.makedirs(outdir, exist_ok=True)

        note = ""
        if args.mock:
            seq = mock_sequence(gene, pos)
            if pos <= len(seq):
                seq = seq[:pos - 1] + wt_aa + seq[pos:]
            mut_seq = seq[:pos - 1] + mut_aa + seq[pos:]
            drop = 45.0 * (float(v.get("alphamissense") or 0.5))
            wt_pdb = mock_pdb(seq)
            mut_pdb = mock_pdb(mut_seq, plddt_center=pos, drop=drop)
            wt_plddt = plddt_from_pdb(wt_pdb)
            mut_plddt = plddt_from_pdb(mut_pdb)
        else:
            acc, seq = uniprot_for_gene(gene)
            if not seq or pos > len(seq):
                note = "sequence_unavailable_or_pos_out_of_range"
                seq = None
            if seq is None:
                rows.append(dict(sample=v.get("sample"), gene=gene, hgvsp=v.get("hgvsp"),
                                 note=note, model=version))
                continue
            if len(seq) > args.max_len:
                note = f"len_{len(seq)}_gt_max_{args.max_len}_skipped"
                rows.append(dict(sample=v.get("sample"), gene=gene, hgvsp=v.get("hgvsp"),
                                 note=note, model=version))
                continue
            mut_seq = seq[:pos - 1] + mut_aa + seq[pos:]
            # WT: prefer AlphaFold DB (skip folding it); else fold WT too.
            wt_pdb = fetch_afdb_pdb(acc) if (args.fetch_wt_afdb and acc) else None
            if wt_pdb is None:
                wt_pdb, wt_plddt = folder.fold(seq)
            else:
                wt_plddt = plddt_from_pdb(wt_pdb)
            mut_pdb, mut_plddt = folder.fold(mut_seq)

        with open(os.path.join(outdir, "wt.pdb"), "w") as fh:
            fh.write(wt_pdb)
        with open(os.path.join(outdir, "mut.pdb"), "w") as fh:
            fh.write(mut_pdb)

        wt_local = local_mean(wt_plddt, pos)
        mut_local = local_mean(mut_plddt, pos)
        # Burial proxy: CA neighbours within ~10 Å of the mutated residue in the mutant.
        burial = neighbour_count(mut_pdb, pos)
        rows.append(dict(
            sample=v.get("sample"), gene=gene, hgvsp=v.get("hgvsp"),
            residue=pos, wt_aa=wt_aa, mut_aa=mut_aa,
            wt_plddt_local=round(wt_local, 2), mut_plddt_local=round(mut_local, 2),
            delta_plddt=round(mut_local - wt_local, 2),
            burial_neighbours=burial,
            verdict=plddt_verdict(mut_local - wt_local),
            pdb_dir=outdir, model=version, note=note,
        ))

    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(root, "structure_impact.tsv"), sep="\t", index=False)
    print(f"esmfold_score: folded {len(out)} missense variants; model={version}")


def neighbour_count(pdb_text, center, cutoff=10.0):
    cas = {}
    for line in pdb_text.splitlines():
        if line.startswith("ATOM") and line[12:16].strip() == "CA":
            resi = int(line[22:26])
            cas[resi] = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
    if center not in cas:
        return 0
    cx, cy, cz = cas[center]
    n = 0
    for resi, (x, y, z) in cas.items():
        if resi == center:
            continue
        if math.dist((cx, cy, cz), (x, y, z)) <= cutoff:
            n += 1
    return n


def plddt_verdict(delta):
    if delta <= -15:
        return "likely_destabilising"
    if delta <= -5:
        return "possibly_destabilising"
    return "uncertain_or_tolerated"


if __name__ == "__main__":
    main()
