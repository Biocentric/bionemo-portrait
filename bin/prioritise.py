#!/usr/bin/env python3
"""
prioritise.py — Stage 0b of bionemo-portrait (the cost controller).

Select the union of variants worth scoring with Evo 2 (target 10^3–10^4), by the
explicit, auditable rule set in conf/prioritisation.config:

  * all ClinVar-listed variants (esp. VUS / conflicting)
  * rare functional (gnomAD AF < rare AND functional consequence)
  * predicted LoF (VEP HIGH impact)
  * curated panels (ACMG SF, PharmCAT core, PRS drivers)
  * non-coding near panel genes

Also draws the per-genome neutral background (common, AF > common threshold) that
the Evo 2 stage uses to turn raw Δ into a percentile.

Writes: prioritised.tsv, background.tsv, prioritisation_summary.json
"""
import argparse
import json
import sys

import pandas as pd


def load_panel(path):
    genes = set()
    if not path:
        return genes
    try:
        with open(path) as fh:
            for line in fh:
                line = line.strip()
                if line and not line.startswith("#"):
                    genes.add(line.upper())
    except FileNotFoundError:
        sys.stderr.write(f"[prioritise] panel not found: {path}\n")
    return genes


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--candidates", required=True)
    ap.add_argument("--rare-af", type=float, default=0.001)
    ap.add_argument("--common-af", type=float, default=0.05)
    ap.add_argument("--max-variants", type=int, default=20000)
    ap.add_argument("--n-background", type=int, default=2000)
    ap.add_argument("--acmg-panel", default=None)
    ap.add_argument("--pgx-panel", default=None)
    ap.add_argument("--functional", default=(
        "missense_variant,splice_donor_variant,splice_acceptor_variant,"
        "splice_region_variant,stop_gained,stop_lost,start_lost,frameshift_variant,"
        "inframe_insertion,inframe_deletion"))
    ap.add_argument("--noncoding", default=(
        "upstream_gene_variant,5_prime_UTR_variant,3_prime_UTR_variant,"
        "splice_region_variant,intron_variant,regulatory_region_variant"))
    args = ap.parse_args()

    df = pd.read_csv(args.candidates, sep="\t")
    df["gene_u"] = df["gene"].astype(str).str.upper()
    functional = set(args.functional.split(","))
    noncoding = set(args.noncoding.split(","))
    panel = load_panel(args.acmg_panel) | load_panel(args.pgx_panel)

    def has_cons(series, wanted):
        return series.apply(lambda c: any(w in str(c) for w in wanted))

    is_clinvar = df["clnsig"].astype(str).ne(".") & df["clnsig"].notna()
    is_vus = df["clnsig"].astype(str).str.contains("Uncertain|Conflicting", case=False, na=False)
    is_rare = df["gnomad_af"] < args.rare_af
    is_functional = has_cons(df["consequence"], functional)
    is_high = df["impact"].astype(str).eq("HIGH")
    in_panel = df["gene_u"].isin(panel) if panel else pd.Series(False, index=df.index)
    is_noncoding = has_cons(df["consequence"], noncoding)

    reasons = []
    for i in df.index:
        r = []
        if is_vus[i]:
            r.append("clinvar_vus")
        elif is_clinvar[i]:
            r.append("clinvar")
        if is_high[i]:
            r.append("high_impact")
        if is_rare[i] and is_functional[i]:
            r.append("rare_functional")
        if in_panel[i]:
            r.append("panel")
        if in_panel[i] and is_noncoding[i]:
            r.append("noncoding_panel")
        reasons.append(r)
    df["select_reasons"] = reasons

    selected = df[df["select_reasons"].apply(len) > 0].copy()

    # Rank & truncate to the cap by priority tier.
    tier = {"clinvar_vus": 0, "high_impact": 1, "rare_functional": 2,
            "panel": 3, "noncoding_panel": 4, "clinvar": 5}
    selected["rank"] = selected["select_reasons"].apply(
        lambda rs: min((tier.get(r, 9) for r in rs), default=9))
    selected = selected.sort_values(["rank", "gnomad_af"]).head(args.max_variants)
    selected["select_reasons"] = selected["select_reasons"].apply(lambda rs: ";".join(rs))

    # Per-genome neutral background: common variants, presumed mostly neutral.
    background = df[df["gnomad_af"] > args.common_af].copy()
    if len(background) > args.n_background:
        background = background.sample(n=args.n_background, random_state=0)

    selected.drop(columns=["gene_u", "rank"]).to_csv("prioritised.tsv", sep="\t", index=False)
    background.drop(columns=["gene_u"]).to_csv("background.tsv", sep="\t", index=False)

    summary = {
        "n_candidates": int(len(df)),
        "n_selected": int(len(selected)),
        "n_background": int(len(background)),
        "breakdown": {
            "clinvar_any": int(is_clinvar.sum()),
            "clinvar_vus": int(is_vus.sum()),
            "high_impact": int(is_high.sum()),
            "rare_functional": int((is_rare & is_functional).sum()),
            "panel": int(in_panel.sum()),
        },
        "capped_at": args.max_variants,
    }
    with open("prioritisation_summary.json", "w") as fh:
        json.dump(summary, fh, indent=2)
    print(f"prioritise: {summary['n_selected']} selected, {summary['n_background']} background")


if __name__ == "__main__":
    main()
