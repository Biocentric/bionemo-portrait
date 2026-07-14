#!/usr/bin/env python3
"""
evo2_score.py — Stage 1 of bionemo-portrait (the centerpiece).

Zero-shot variant-effect prediction with Evo 2 7B, run DIRECTLY from open weights
(ArcInstitute `evo2` / Vortex StripedHyena2) — NOT the NIM, which needs 48 GB.
On a 16 GB RTX 5070 Ti only `evo2_7b_base` (bf16, ~13.8 GB, ~8k ctx) fits, which
matches the ±4 kb variant windows exactly.

Scoring principle (plan doc 03):
    Δ(variant) = LL(ALT window) − LL(REF window)      [per-base mean log-likelihood]
Strongly negative Δ → the ALT sequence breaks the genome "grammar" the model
learned → predicted deleterious / loss-of-function. Works identically for coding
and non-coding variants — the point of using Evo 2 at all.

Raw Δ is turned into a self-calibrated percentile against a per-genome neutral
null (common gnomAD variants). Emits the two flagship artifacts: the VUS-triage
table and the non-coding spotlight.

`--mock` runs a deterministic, GPU-free surrogate for CI / smoke testing.
"""
import argparse
import hashlib
import sys

import numpy as np
import pandas as pd

SEVERITY = {
    "stop_gained": 1.0, "frameshift_variant": 1.0, "splice_donor_variant": 0.95,
    "splice_acceptor_variant": 0.95, "start_lost": 0.9, "stop_lost": 0.85,
    "missense_variant": 0.6, "inframe_deletion": 0.55, "inframe_insertion": 0.55,
    "splice_region_variant": 0.5, "5_prime_UTR_variant": 0.35, "3_prime_UTR_variant": 0.3,
    "upstream_gene_variant": 0.25, "intron_variant": 0.2, "regulatory_region_variant": 0.3,
}


# ---------------------------------------------------------------------------
# Reference access
# ---------------------------------------------------------------------------
def load_reference(path):
    """Return a callable fetch(chrom, start0, end0) -> sequence (upper)."""
    try:
        import pysam
        fa = pysam.FastaFile(path)
        return lambda c, s, e: fa.fetch(c, max(0, s), e).upper()
    except Exception as e:  # mock / no pysam: read whole (small) FASTA into memory
        sys.stderr.write(f"[evo2] pysam unavailable ({e}); using stdlib FASTA reader.\n")
        seqs, name, buf = {}, None, []
        with open(path) as fh:
            for line in fh:
                if line.startswith(">"):
                    if name:
                        seqs[name] = "".join(buf)
                    name = line[1:].split()[0]
                    buf = []
                else:
                    buf.append(line.strip())
            if name:
                seqs[name] = "".join(buf)
        return lambda c, s, e: seqs.get(c, "")[max(0, s):e].upper()


def build_windows(fetch, chrom, pos, ref, alt, W):
    """Return (ref_window, alt_window). pos is 1-based."""
    start0 = pos - 1 - W
    clamp = max(0, start0)
    off = (pos - 1) - clamp                       # variant offset inside the window
    end0 = pos - 1 + len(ref) + W
    ref_win = fetch(chrom, clamp, end0)
    if off > len(ref_win):
        return ref_win, ref_win
    alt_win = ref_win[:off] + alt + ref_win[off + len(ref):]
    return ref_win, alt_win


# ---------------------------------------------------------------------------
# Evo 2 backends
# ---------------------------------------------------------------------------
class Evo2Backend:
    """Real Evo 2 open-weights backend (loaded once, reused for the whole run)."""

    def __init__(self, model_name, batch_size):
        from evo2 import Evo2  # noqa: heavy import, GPU only
        self.model = Evo2(model_name)
        self.batch = batch_size
        self.version = self._version(model_name)

    @staticmethod
    def _version(model_name):
        try:
            import evo2
            return f"evo2={getattr(evo2, '__version__', '?')};model={model_name}"
        except Exception:
            return f"model={model_name}"

    def mean_ll(self, seqs):
        """Per-base mean log-likelihood for each sequence (length-normalised)."""
        # ArcInstitute evo2 exposes score_sequences -> list of mean log-likelihoods.
        out = self.model.score_sequences(list(seqs), batch_size=self.batch)
        return [float(x) for x in out]


class MockBackend:
    """Deterministic GPU-free surrogate: LL derived from sequence composition +
    a stable hash, so Δ is reproducible and non-trivial without any model."""

    version = "mock-evo2-surrogate-1"

    def __init__(self, *_):
        pass

    def mean_ll(self, seqs):
        out = []
        for s in seqs:
            if not s:
                out.append(0.0)
                continue
            gc = (s.count("G") + s.count("C")) / len(s)
            h = int(hashlib.sha1(s.encode()).hexdigest(), 16) % 10_000 / 10_000.0
            out.append(-1.0 - 0.5 * gc - 0.2 * h)   # ~ log-likelihood in arbitrary nats
        return out


def mock_delta(row):
    """A biology-aware deterministic Δ so the smoke-test tables are meaningful."""
    sev = max((w for c, w in SEVERITY.items() if c in str(row.get("consequence", ""))),
              default=0.1)
    am = row.get("alphamissense") or 0.0
    cadd = (row.get("cadd") or 0.0) / 40.0
    key = f"{row['chrom']}:{row['pos']}:{row['ref']}:{row['alt']}"
    noise = (int(hashlib.sha1(key.encode()).hexdigest(), 16) % 1000) / 1000.0 - 0.5
    return -(0.4 * sev + 0.9 * am + 0.4 * cadd) + 0.15 * noise


# ---------------------------------------------------------------------------
def score_table(df, fetch, backend, W, mock):
    deltas = []
    for _, row in df.iterrows():
        if mock:
            deltas.append(mock_delta(row))
            continue
        ref_win, alt_win = build_windows(fetch, row["chrom"], int(row["pos"]),
                                          str(row["ref"]), str(row["alt"]), W)
        ll_ref, ll_alt = backend.mean_ll([ref_win, alt_win])
        deltas.append(ll_alt - ll_ref)
    return np.array(deltas, dtype=float)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prioritised", required=True)
    ap.add_argument("--background", required=True)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--window", type=int, default=4096)
    ap.add_argument("--model", default="evo2_7b_base")
    ap.add_argument("--batch", type=int, default=1)
    ap.add_argument("--mock", action="store_true")
    args = ap.parse_args()

    df = pd.read_csv(args.prioritised, sep="\t")
    bg = pd.read_csv(args.background, sep="\t")

    fetch = load_reference(args.fasta)
    backend = MockBackend() if args.mock else Evo2Backend(args.model, args.batch)
    sys.stderr.write(f"[evo2] backend version: {backend.version}\n")

    # Per-genome neutral null (common variants) → percentile calibration.
    bg_delta = score_table(bg, fetch, backend, args.window, args.mock) if len(bg) else np.array([0.0])
    mu, sd = float(np.mean(bg_delta)), float(np.std(bg_delta) or 1e-6)

    delta = score_table(df, fetch, backend, args.window, args.mock)
    df["evo2_delta"] = delta
    df["evo2_z"] = (delta - mu) / sd
    # "more disruptive than X% of common variants" — more negative Δ ranks higher.
    df["evo2_disruptive_pct"] = [
        100.0 * float(np.mean(bg_delta > d)) for d in delta
    ]
    df["evo2_model"] = backend.version

    cols = ["sample", "variant_key", "chrom", "pos", "ref", "alt", "gene", "consequence",
            "impact", "hgvsp", "gnomad_af", "clnsig", "alphamissense", "revel", "sift",
            "polyphen", "cadd", "select_reasons",
            "evo2_delta", "evo2_z", "evo2_disruptive_pct", "evo2_model"]
    cols = [c for c in cols if c in df.columns]
    scores = df[cols].sort_values("evo2_delta")
    scores.to_csv("variant_scores.tsv", sep="\t", index=False)

    # Flagship 1: VUS triage — ClinVar VUS ranked by Evo 2 confidence of disruption.
    vus = scores[scores["clnsig"].astype(str).str.contains("Uncertain|Conflicting",
                                                            case=False, na=False)]
    vus = vus.sort_values("evo2_delta")
    vus.to_csv("vus_triage.tsv", sep="\t", index=False)

    # Flagship 2: non-coding spotlight — the view conventional pipelines can't make.
    nc_terms = ("UTR", "upstream", "intron", "regulatory", "splice_region", "TF_binding")
    noncoding = scores[scores["consequence"].astype(str).apply(
        lambda c: any(t in c for t in nc_terms))]
    noncoding = noncoding.sort_values("evo2_delta")
    noncoding.to_csv("noncoding_spotlight.tsv", sep="\t", index=False)

    print(f"evo2_score: scored {len(scores)} variants "
          f"({len(vus)} VUS, {len(noncoding)} non-coding); model={backend.version}")


if __name__ == "__main__":
    main()
