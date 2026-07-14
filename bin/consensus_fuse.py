#!/usr/bin/env python3
"""
consensus_fuse.py — fuse Evo 2 with the dbNSFP scores GenomePortrait already
carries into ONE transparent, calibrated deleteriousness call per variant — and
explicitly surface DISAGREEMENTS (the scientifically interesting cases), rather
than hiding them.

Every component is kept in the output so a reader can see when the models
diverge. This is a rank-average blend; the calibration doc (plan doc 06) explains
fitting a logistic blend on ClinVar P/B for a probability instead.

Writes: consensus.tsv
"""
import argparse

import numpy as np
import pandas as pd


def to_del(row):
    """Return a dict of predictor -> deleteriousness in [0,1] (higher = worse)."""
    d = {}
    if "evo2_disruptive_pct" in row and pd.notna(row["evo2_disruptive_pct"]):
        d["evo2"] = float(row["evo2_disruptive_pct"]) / 100.0
    if pd.notna(row.get("alphamissense")):
        d["alphamissense"] = float(row["alphamissense"])
    if pd.notna(row.get("revel")):
        d["revel"] = float(row["revel"])
    if pd.notna(row.get("cadd")):
        d["cadd"] = min(float(row["cadd"]) / 40.0, 1.0)
    if pd.notna(row.get("sift")):
        d["sift"] = 1.0 - float(row["sift"])          # low SIFT => deleterious
    if pd.notna(row.get("polyphen")):
        d["polyphen"] = float(row["polyphen"])
    return d


def call(score):
    if score is None or np.isnan(score):
        return "insufficient_evidence"
    if score >= 0.66:
        return "predicted_deleterious"
    if score >= 0.4:
        return "uncertain"
    return "predicted_tolerated"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--scores", required=True, help="evo2 variant_scores.tsv")
    ap.add_argument("--structure", default=None, help="structure_impact.tsv (optional)")
    args = ap.parse_args()

    df = pd.read_csv(args.scores, sep="\t")

    struct = None
    if args.structure:
        try:
            struct = pd.read_csv(args.structure, sep="\t")
        except Exception:
            struct = None

    out = []
    for _, row in df.iterrows():
        comp = to_del(row)
        score = float(np.mean(list(comp.values()))) if comp else np.nan
        clnsig = str(row.get("clnsig", "."))
        evo2 = comp.get("evo2")
        am = comp.get("alphamissense")

        # Disagreement heuristics (the interesting cases).
        flags = []
        if "benign" in clnsig.lower() and score >= 0.66:
            flags.append("clinvar_benign_but_models_deleterious")
        if evo2 is not None and am is not None and abs(evo2 - am) >= 0.5:
            flags.append("evo2_vs_alphamissense_divergent")
        if ("uncertain" in clnsig.lower() or "conflicting" in clnsig.lower()) and score >= 0.66:
            flags.append("clinvar_vus_flagged_deleterious")

        rec = dict(
            sample=row.get("sample"),
            variant_key=row.get("variant_key"),
            gene=row.get("gene"), consequence=row.get("consequence"),
            hgvsp=row.get("hgvsp"), clnsig=clnsig,
            evo2_delta=row.get("evo2_delta"),
            evo2_disruptive_pct=row.get("evo2_disruptive_pct"),
            alphamissense=row.get("alphamissense"), revel=row.get("revel"),
            cadd=row.get("cadd"), sift=row.get("sift"), polyphen=row.get("polyphen"),
            n_predictors=len(comp),
            consensus_score=round(score, 4) if not np.isnan(score) else None,
            consensus_call=call(score),
            disagreement=";".join(flags),
        )
        if struct is not None and "hgvsp" in struct.columns:
            m = struct[struct["hgvsp"].astype(str) == str(row.get("hgvsp"))]
            if len(m):
                rec["delta_plddt"] = m.iloc[0].get("delta_plddt")
                rec["structure_verdict"] = m.iloc[0].get("verdict")
        out.append(rec)

    res = pd.DataFrame(out).sort_values("consensus_score", ascending=False, na_position="last")
    res.to_csv("consensus.tsv", sep="\t", index=False)
    n_flag = int((res["disagreement"] != "").sum())
    print(f"consensus_fuse: {len(res)} variants fused; {n_flag} flagged disagreements")


if __name__ == "__main__":
    main()
