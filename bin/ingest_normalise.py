#!/usr/bin/env python3
"""
ingest_normalise.py — Stage 0a of bionemo-portrait.

Read a GenomePortrait annotated SNV/indel VCF (VEP + SnpSift: gnomAD v4, ClinVar,
dbNSFP) and emit a single tidy table of candidate variants with the annotations
the downstream stages need. Writes:

    candidates.tsv      (always — passed between processes)
    candidates.parquet  (best effort — the documented output artifact)

Pure stdlib + pandas; no pysam needed here (windows are fetched later, in the
Evo 2 stage, against the reference FASTA).
"""
import argparse
import gzip
import json
import re
import sys

import pandas as pd

# Candidate INFO keys for each annotation, tried in order (GenomePortrait /
# VEP / SnpSift naming varies across configs).
AF_KEYS = ["gnomADg_AF", "gnomADe_AF", "gnomAD_AF", "gnomAD_genomes_AF", "AF_gnomad", "AF"]
CLNSIG_KEYS = ["CLNSIG", "ClinVar_CLNSIG", "clinvar_sig"]
DBNSFP = {
    "alphamissense": ["dbNSFP_AlphaMissense", "AlphaMissense_score", "dbNSFP_AlphaMissense_score"],
    "revel": ["dbNSFP_REVEL", "REVEL_score", "dbNSFP_REVEL_score"],
    "sift": ["dbNSFP_SIFT", "SIFT_score", "dbNSFP_SIFT_score"],
    "polyphen": ["dbNSFP_Polyphen2", "Polyphen2_HVAR_score", "dbNSFP_Polyphen2_HVAR_score"],
    "cadd": ["dbNSFP_CADD", "CADD_phred", "dbNSFP_CADD_phred"],
}


def opener(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path, "r")


def parse_csq_format(header_lines):
    """Return the ordered field names of the VEP CSQ/ANN INFO, or None."""
    for line in header_lines:
        m = re.search(r'ID=(CSQ|ANN)[,>].*?Format:?\s*([^">]+)', line)
        if m:
            fields = re.split(r"[|]", m.group(2).strip())
            return m.group(1), [f.strip() for f in fields]
    return None, None


def get_info(info, keys, default="."):
    for k in keys:
        if k in info and info[k] not in ("", "."):
            return info[k]
    return default


def to_float(v):
    try:
        # dbNSFP packs multi-transcript values as "0.9,0.8,." — take the max defined.
        vals = [float(x) for x in re.split(r"[,;&|]", str(v)) if x not in ("", ".")]
        return max(vals) if vals else None
    except ValueError:
        return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--vcf", required=True)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--out-prefix", default="candidates")
    args = ap.parse_args()

    header, records = [], []
    with opener(args.vcf) as fh:
        for line in fh:
            if line.startswith("##"):
                header.append(line.rstrip("\n"))
                continue
            if line.startswith("#CHROM"):
                continue
            records.append(line.rstrip("\n"))

    csq_id, csq_fields = parse_csq_format(header)
    # Fallback field order used by the bundled test data.
    if csq_fields is None:
        csq_id, csq_fields = "CSQ", ["Consequence", "IMPACT", "SYMBOL", "Gene", "Feature", "HGVSp"]
    fmap = {name.lower(): i for i, name in enumerate(csq_fields)}

    def csq_get(parts, *names):
        for n in names:
            i = fmap.get(n.lower())
            if i is not None and i < len(parts) and parts[i] not in ("", "."):
                return parts[i]
        return "."

    rows = []
    for rec in records:
        c = rec.split("\t")
        if len(c) < 8:
            continue
        chrom, pos, vid, ref, alt, _qual, filt, info_str = c[:8]
        info = {}
        for kv in info_str.split(";"):
            if "=" in kv:
                k, v = kv.split("=", 1)
                info[k] = v
            else:
                info[kv] = True

        # Most severe / first CSQ transcript block (GenomePortrait picks canonical).
        cons = impact = gene = geneid = transcript = hgvsp = "."
        raw_csq = info.get(csq_id, "")
        if raw_csq:
            first = raw_csq.split(",")[0].split("|")
            cons = csq_get(first, "Consequence")
            impact = csq_get(first, "IMPACT")
            gene = csq_get(first, "SYMBOL", "Gene_Name")
            geneid = csq_get(first, "Gene")
            transcript = csq_get(first, "Feature", "Feature_ID")
            hgvsp = csq_get(first, "HGVSp", "HGVS_p")

        row = {
            "sample": args.sample,
            "chrom": chrom,
            "pos": int(pos),
            "id": vid,
            "ref": ref,
            "alt": alt.split(",")[0],  # first ALT (GP VCFs are split by bcftools norm)
            "filter": filt,
            "consequence": cons,
            "impact": impact,
            "gene": gene,
            "gene_id": geneid,
            "transcript": transcript,
            "hgvsp": hgvsp,
            "gnomad_af": to_float(get_info(info, AF_KEYS, default=None)),
            "clnsig": get_info(info, CLNSIG_KEYS),
        }
        for name, keys in DBNSFP.items():
            row[name] = to_float(get_info(info, keys, default=None))
        rows.append(row)

    df = pd.DataFrame(rows)
    if df.empty:
        sys.exit("ingest_normalise: no variant records parsed from " + args.vcf)

    # gnomAD AF missing = treat as novel (rare) so it survives the gate.
    df["gnomad_af"] = df["gnomad_af"].fillna(0.0)
    df["variant_key"] = (
        df["chrom"].astype(str) + ":" + df["pos"].astype(str)
        + ":" + df["ref"] + ">" + df["alt"]
    )

    tsv = f"{args.out_prefix}.tsv"
    df.to_csv(tsv, sep="\t", index=False)
    try:
        df.to_parquet(f"{args.out_prefix}.parquet", index=False)
    except Exception as e:  # pyarrow/fastparquet not installed — TSV is the contract carrier
        sys.stderr.write(f"[ingest] parquet skipped ({e}); TSV written.\n")

    summary = {
        "sample": args.sample,
        "n_variants": int(len(df)),
        "n_clinvar": int((df["clnsig"] != ".").sum()),
        "n_missense": int((df["consequence"].str.contains("missense", na=False)).sum()),
        "csq_source": csq_id,
    }
    sys.stderr.write(json.dumps(summary) + "\n")
    print(f"ingest_normalise: wrote {len(df)} candidates -> {tsv}")


if __name__ == "__main__":
    main()
