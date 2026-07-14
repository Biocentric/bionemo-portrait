#!/usr/bin/env python3
"""
build_report.py — Stage 6 of bionemo-portrait.

Assemble a self-contained "AI Mechanism Layer" HTML supplement from the stage
outputs: the VUS-triage table, the non-coding spotlight, the fused consensus
(with disagreements surfaced), structural impact, and PGx binding-affinity. No
external assets — nothing leaves the box (privacy), works fully offline.

Every prediction is wrapped in the same non-clinical, hypothesis-only framing as
the rest of GenomePortrait (docs/ethics.md). Pure stdlib.
"""
import argparse
import csv
import html
import json
import os


def read_tsv(path, limit=None):
    if not path or not os.path.exists(path):
        return [], []
    with open(path, newline="") as fh:
        r = csv.reader(fh, delimiter="\t")
        rows = list(r)
    if not rows:
        return [], []
    header, data = rows[0], rows[1:]
    if limit:
        data = data[:limit]
    return header, data


def table(header, data, cols=None, empty="No rows."):
    if not header:
        return f'<p class="muted">{empty}</p>'
    idx = list(range(len(header))) if not cols else [header.index(c) for c in cols if c in header]
    show_head = [header[i] for i in idx]
    th = "".join(f"<th>{html.escape(h)}</th>" for h in show_head)
    trs = []
    for row in data:
        tds = "".join(f"<td>{html.escape(row[i]) if i < len(row) else ''}</td>" for i in idx)
        trs.append(f"<tr>{tds}</tr>")
    if not trs:
        return f'<p class="muted">{empty}</p>'
    return f'<table><thead><tr>{th}</tr></thead><tbody>{"".join(trs)}</tbody></table>'


CSS = """
:root{--bg:#0d1117;--card:#161b22;--fg:#e6edf3;--muted:#8b949e;--accent:#58a6ff;
--warn:#d29922;--bad:#f85149;--good:#3fb950;--border:#30363d}
@media (prefers-color-scheme:light){:root{--bg:#ffffff;--card:#f6f8fa;--fg:#1f2328;
--muted:#656d76;--accent:#0969da;--border:#d0d7de}}
*{box-sizing:border-box}body{margin:0;background:var(--bg);color:var(--fg);
font:15px/1.5 -apple-system,Segoe UI,Roboto,Helvetica,Arial,sans-serif}
.wrap{max-width:1100px;margin:0 auto;padding:2rem 1.25rem}
h1{font-size:1.7rem;margin:.2rem 0}h2{margin-top:2.2rem;border-bottom:1px solid var(--border);
padding-bottom:.35rem}.sub{color:var(--muted)}
.disclaimer{background:rgba(210,153,34,.12);border:1px solid var(--warn);
border-radius:8px;padding:.9rem 1.1rem;margin:1.2rem 0}
.cards{display:flex;flex-wrap:wrap;gap:.8rem;margin:1rem 0}
.card{background:var(--card);border:1px solid var(--border);border-radius:8px;
padding:.8rem 1rem;min-width:150px}.card .n{font-size:1.6rem;font-weight:700}
.card .l{color:var(--muted);font-size:.82rem}
.tablewrap{overflow-x:auto;border:1px solid var(--border);border-radius:8px}
table{border-collapse:collapse;width:100%;font-size:.86rem}
th,td{padding:.45rem .6rem;text-align:left;border-bottom:1px solid var(--border);
white-space:nowrap}th{background:var(--card);position:sticky;top:0}
.muted{color:var(--muted)}.flag{color:var(--bad);font-weight:600}
code{background:var(--card);padding:.1rem .35rem;border-radius:4px}
footer{margin-top:3rem;color:var(--muted);font-size:.82rem;border-top:1px solid var(--border);
padding-top:1rem}
"""


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sample", required=True)
    ap.add_argument("--consensus", default="consensus.tsv")
    ap.add_argument("--vus", default="vus_triage.tsv")
    ap.add_argument("--noncoding", default="noncoding_spotlight.tsv")
    ap.add_argument("--structure", default="structure_impact.tsv")
    ap.add_argument("--pgx", default="affinity.tsv")
    ap.add_argument("--summary", default="prioritisation_summary.json")
    ap.add_argument("--mock", action="store_true")
    ap.add_argument("--out", default="bionemo_report.html")
    args = ap.parse_args()

    summ = {}
    if os.path.exists(args.summary):
        summ = json.load(open(args.summary))

    ch, cons = read_tsv(args.consensus)
    del_rows = [r for r in cons if ch and "consensus_call" in ch
                and r[ch.index("consensus_call")] == "predicted_deleterious"]
    dis_rows = [r for r in cons if ch and "disagreement" in ch
                and r[ch.index("disagreement")].strip()]
    vh, vus = read_tsv(args.vus, limit=100)
    nh, nc = read_tsv(args.noncoding, limit=100)
    sh, st = read_tsv(args.structure, limit=200)
    ph, pgx = read_tsv(args.pgx, limit=200)

    model_note = "MOCK surrogate scores (no GPU) — for wiring/CI only." if args.mock else ""

    cards = [
        ("Prioritised variants", summ.get("n_selected", len(cons))),
        ("Predicted deleterious", len(del_rows)),
        ("Model disagreements", len(dis_rows)),
        ("VUS triaged", len(vus)),
        ("Non-coding flagged", len(nc)),
        ("Structures folded", len(st)),
    ]
    cards_html = "".join(
        f'<div class="card"><div class="n">{n}</div><div class="l">{html.escape(l)}</div></div>'
        for l, n in cards)

    parts = [f"""<!doctype html><html><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>AI Mechanism Layer — {html.escape(args.sample)}</title><style>{CSS}</style></head>
<body><div class="wrap">
<h1>AI Mechanism Layer</h1>
<div class="sub">GenomePortrait &times; BioNeMo companion &middot; sample
<code>{html.escape(args.sample)}</code> &middot; single RTX 5070 Ti (open-weights)</div>
<div class="disclaimer"><strong>Research-grade, non-clinical.</strong> Every score below
is AI-generated <em>hypothesis generation</em>, not diagnosis or treatment guidance.
Foundation-model scores are probabilistic and miscalibrate on rare contexts; a
confident score is not a correct one. VUS "disagreements" are prompts for curiosity /
professional follow-up, <strong>not</strong> reclassification. PGx figures illustrate an
<em>already-reported</em> PharmCAT/CPIC call and are never dosing advice. {html.escape(model_note)}</div>
<div class="cards">{cards_html}</div>"""]

    parts.append("<h2>VUS triage &mdash; where the databases are silent but Evo&nbsp;2 is not</h2>")
    parts.append('<p class="sub">ClinVar uncertain / conflicting variants, ranked by Evo&nbsp;2 '
                 'confidence of disruption (most negative &Delta; first).</p>')
    parts.append('<div class="tablewrap">' + table(
        vh, vus, cols=["gene", "hgvsp", "consequence", "clnsig", "evo2_delta",
                       "evo2_disruptive_pct", "alphamissense", "cadd"]) + "</div>")

    parts.append("<h2>Non-coding spotlight</h2>")
    parts.append('<p class="sub">Rare promoter / UTR / splice-region / intronic variants '
                 'in panel genes &mdash; the view conventional predictors cannot make.</p>')
    parts.append('<div class="tablewrap">' + table(
        nh, nc, cols=["gene", "chrom", "pos", "consequence", "gnomad_af",
                      "evo2_delta", "evo2_disruptive_pct"]) + "</div>")

    parts.append("<h2>Consensus &mdash; Evo&nbsp;2 fused with dbNSFP, disagreements surfaced</h2>")
    parts.append('<p class="sub">Top predicted-deleterious calls. Components are always shown '
                 'so you can see when the models diverge.</p>')
    parts.append('<div class="tablewrap">' + table(
        ch, del_rows[:100], cols=["gene", "hgvsp", "consequence", "clnsig",
                                  "consensus_score", "consensus_call", "evo2_disruptive_pct",
                                  "alphamissense", "revel", "cadd", "disagreement"]) + "</div>")
    if dis_rows:
        parts.append('<h3 class="flag">Flagged disagreements</h3>')
        parts.append('<div class="tablewrap">' + table(
            ch, dis_rows[:100], cols=["gene", "hgvsp", "clnsig", "consensus_call",
                                      "disagreement"]) + "</div>")

    if st:
        parts.append("<h2>Structural impact (ESMFold mutant vs AlphaFold-DB WT)</h2>")
        parts.append('<p class="sub">&Delta;pLDDT around the mutated residue and a burial proxy. '
                     'pLDDT confidence is <em>not</em> functional truth. PDBs are on disk under '
                     '<code>structure/&lt;gene&gt;_&lt;hgvsp&gt;/</code>.</p>')
        parts.append('<div class="tablewrap">' + table(
            sh, st, cols=["gene", "hgvsp", "residue", "wt_aa", "mut_aa",
                          "wt_plddt_local", "mut_plddt_local", "delta_plddt",
                          "burial_neighbours", "verdict"]) + "</div>")

    if pgx:
        parts.append("<h2>Pharmacogenomics &mdash; Boltz-2 binding affinity (illustrative)</h2>")
        parts.append('<p class="sub">Reference vs star-allele enzyme co-folded with the drug. '
                     'Illustrates an already-reported PharmCAT/CPIC call &mdash; never dosing advice.</p>')
        parts.append('<div class="tablewrap">' + table(
            ph, pgx, cols=["gene", "drug", "diplotype", "phenotype", "wt_affinity",
                           "var_affinity", "affinity_shift", "binding_altered"]) + "</div>")

    # Collect model tags from the score tables if present.
    versions = set()
    for hdr, data in [(vh, vus), (sh, st), (ph, pgx)]:
        if hdr and "model" in hdr:
            versions.update(r[hdr.index("model")] for r in data if len(r) > hdr.index("model"))
        if hdr and "evo2_model" in hdr:
            versions.update(r[hdr.index("evo2_model")] for r in data if len(r) > hdr.index("evo2_model"))

    parts.append(f"""<footer>
<div><strong>Models / versions:</strong> {html.escape(', '.join(sorted(v for v in versions if v)) or 'n/a')}</div>
<div><strong>Prioritisation:</strong> {html.escape(json.dumps(summ.get('breakdown', {})))}</div>
<div>Generated by <code>Biocentric/bionemo-portrait</code>. Public data in, calibrated and
version-pinned scores out, self-hosted for privacy. See <code>docs/ethics.md</code>.</div>
</footer></div></body></html>""")

    with open(args.out, "w", encoding="utf-8") as fh:
        fh.write("\n".join(parts))
    print(f"build_report: wrote {args.out}")


if __name__ == "__main__":
    main()
