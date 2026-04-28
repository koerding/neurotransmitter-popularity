#!/usr/bin/env python3
"""
Neurotransmitter PubMed prevalence analysis.

For each candidate neurotransmitter / neuromodulator, count PubMed papers
in 2015-2025 whose title/abstract mentions the molecule (canonical names
and disambiguated abbreviations) AND a neuroscience-scope clause
(brain / neuron / synaptic / neurotransmitter / CNS / ...). The scope
clause matters for molecules with large non-CNS literatures (ATP,
adenosine, nitric oxide, vasopressin, ...): without it, "popularity"
becomes "molecule frequency in all of biomedicine," which is not the
intended question.

The outputs are:
    queries.json          every constructed query, saved before fetch
    nts.csv / nts.json    per-NT counts, log values, ESearch URLs
    prevalence.png        horizontal lollipop chart, colored by group

Usage:
    python3 run.py --email YOU@example.com
    python3 run.py --dry-run         # print queries; no NCBI calls
"""

from __future__ import annotations
import argparse, csv, datetime as dt, json, math, sys, time
import urllib.parse, urllib.request, urllib.error
from collections import defaultdict
from pathlib import Path

NCBI_ESEARCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
DATE_FILTER = '("2015"[PDAT] : "2025"[PDAT])'
TOOL_NAME = "neurotransmitter_prevalence"

# Neuroscience-scope filter applied to every query.
# Keeps the comparison about "popularity as a neural signaling molecule",
# not "popularity in all of biomedicine". E.g. without this clause, ATP
# would be dominated by energy-metabolism papers and nitric oxide by
# cardiovascular papers.
NEURO_SCOPE = (
    '(brain[tiab] OR neuron*[tiab] OR neural[tiab] OR synap*[tiab] '
    'OR neurotransmit*[tiab] OR neuromodulat*[tiab] OR CNS[tiab] '
    'OR "central nervous system"[tiab])'
)

# (name, group, phrases, ambigs)
#   phrases : list[str]      unambiguous canonical phrases / synonyms
#   ambigs  : list[(abbr, ctx_OR)]  abbreviation forms with a required
#             AND context, written as 'a OR b OR "two words"' — each
#             term gets [tiab] tagged automatically.
NEUROTRANSMITTERS = [
    # ---- Amino acid neurotransmitters ----
    ("glutamate", "amino acid",
        ["glutamate", "glutamic acid"], []),
    ("GABA", "amino acid",
        ["GABA", "gamma-aminobutyric acid", "gamma aminobutyric acid",
         "γ-aminobutyric acid"], []),
    ("glycine", "amino acid", ["glycine"], []),
    ("D-serine", "amino acid", ["D-serine"], []),
    ("taurine", "amino acid", ["taurine"], []),

    # ---- Monoamines ----
    ("dopamine", "monoamine", ["dopamine"], []),
    ("serotonin", "monoamine",
        ["serotonin", "5-hydroxytryptamine"],
        [("5-HT", "serotonin OR receptor OR neuron* OR brain")]),
    ("norepinephrine", "monoamine",
        ["norepinephrine", "noradrenaline"], []),
    ("epinephrine", "monoamine",
        ["epinephrine", "adrenaline"], []),
    ("histamine", "monoamine", ["histamine"], []),

    # ---- Acetylcholine ----
    ("acetylcholine", "cholinergic",
        ["acetylcholine"],
        [("ACh", "cholinergic OR muscarinic OR nicotinic OR acetylcholine")]),

    # ---- Classic neuropeptides ----
    ("oxytocin", "neuropeptide", ["oxytocin"], []),
    ("vasopressin", "neuropeptide",
        ["vasopressin", "arginine vasopressin"],
        [("AVP", "vasopressin OR neuropeptide OR hypothalam*")]),
    ("substance P", "neuropeptide", ["substance P"], []),
    ("cholecystokinin", "neuropeptide",
        ["cholecystokinin"],
        [("CCK", "cholecystokinin OR neuropeptide")]),
    ("neuropeptide Y", "neuropeptide",
        ["neuropeptide Y"],
        [("NPY", "neuropeptide OR Y receptor")]),
    ("galanin", "neuropeptide", ["galanin"], []),
    ("somatostatin", "neuropeptide",
        ["somatostatin"],
        [("SST", "somatostatin OR neuropeptide OR interneuron*")]),
    ("neurotensin", "neuropeptide", ["neurotensin"], []),
    ("vasoactive intestinal peptide", "neuropeptide",
        ["vasoactive intestinal peptide"],
        [("VIP", "vasoactive OR intestinal OR neuropeptide OR receptor")]),
    ("calcitonin gene-related peptide", "neuropeptide",
        ["calcitonin gene-related peptide",
         "calcitonin gene related peptide"],
        [("CGRP", "calcitonin OR migraine OR peptide")]),
    ("corticotropin-releasing factor", "neuropeptide",
        ["corticotropin-releasing factor",
         "corticotropin releasing factor",
         "corticotropin-releasing hormone",
         "corticotropin releasing hormone"],
        [("CRH", "corticotropin OR stress OR releasing"),
         ("CRF", "corticotropin OR stress OR releasing")]),
    ("orexin", "neuropeptide",
        ["orexin", "orexin A", "orexin B", "hypocretin"], []),
    ("melanin-concentrating hormone", "neuropeptide",
        ["melanin-concentrating hormone",
         "melanin concentrating hormone"],
        [("MCH", "melanin OR hypothalam* OR feeding")]),
    ("kisspeptin", "neuropeptide", ["kisspeptin"], []),
    ("gonadotropin-releasing hormone", "neuropeptide",
        ["gonadotropin-releasing hormone",
         "gonadotropin releasing hormone",
         "luteinizing hormone-releasing hormone"],
        [("GnRH", "gonadotropin OR pituitary OR hypothalam*")]),
    ("thyrotropin-releasing hormone", "neuropeptide",
        ["thyrotropin-releasing hormone",
         "thyrotropin releasing hormone"],
        [("TRH", "thyrotropin OR releasing OR hypothalam*")]),

    # ---- Opioid peptides ----
    ("enkephalin", "opioid peptide",
        ["enkephalin", "enkephalins",
         "leu-enkephalin", "met-enkephalin"], []),
    ("endorphin", "opioid peptide",
        ["endorphin", "endorphins",
         "beta-endorphin", "β-endorphin"], []),
    ("dynorphin", "opioid peptide",
        ["dynorphin", "dynorphins"], []),

    # ---- Gasotransmitters ----
    ("nitric oxide", "gasotransmitter", ["nitric oxide"], []),
    ("carbon monoxide", "gasotransmitter", ["carbon monoxide"], []),
    ("hydrogen sulfide", "gasotransmitter",
        ["hydrogen sulfide"],
        [("H2S", "gasotransmitter OR signaling OR sulfide")]),

    # ---- Purinergic ----
    ("ATP", "purinergic",
        ["adenosine triphosphate"],
        [("ATP", "purinergic OR P2X OR P2Y OR neurotransmit* OR synap*")]),
    ("adenosine", "purinergic", ["adenosine"], []),

    # ---- Endocannabinoids ----
    ("endocannabinoid", "lipid",
        ["endocannabinoid", "endocannabinoids",
         "anandamide", "arachidonoylethanolamide",
         "2-arachidonoylglycerol", "2-AG"], []),
]


# ---------- Query construction ----------

def context_to_query(ctx: str) -> str:
    """'a OR "two words" OR b' -> '(a[tiab] OR "two words"[tiab] OR b[tiab])'."""
    terms = [t.strip() for t in ctx.split(" OR ") if t.strip()]
    return "(" + " OR ".join(f"{t}[tiab]" for t in terms) + ")"


def nt_term(nt) -> str:
    """OR-joined PubMed term for a single NT (no scope or date filter)."""
    _, _, phrases, ambigs = nt
    parts = [f'"{p}"[tiab]' for p in phrases]
    for abbr, ctx in ambigs:
        if ctx:
            parts.append(f'("{abbr}"[tiab] AND {context_to_query(ctx)})')
        else:
            parts.append(f'"{abbr}"[tiab]')
    return "(" + " OR ".join(parts) + ")"


def validate_nts(nts):
    names = [n[0] for n in nts]
    seen = set()
    dups = [n for n in names if (n in seen) or seen.add(n)]
    if dups:
        raise ValueError(f"duplicate NT names: {dups}")


def build_queries(nts):
    """Construct one query per NT, ANDed with the neuroscience scope and
    the date window. Saved up front so we have a record even if the
    fetch crashes."""
    validate_nts(nts)
    out = []
    for n in nts:
        name, group, *_ = n
        q = f"({nt_term(n)}) AND {NEURO_SCOPE} AND {DATE_FILTER}"
        out.append({"name": name, "group": group, "query": q})
    return out


# ---------- NCBI fetch ----------

def esearch_count(term, email=None, api_key=None, retries=4, sleep_s=0.34):
    """Call NCBI ESearch and return (count, full_url). Linear backoff
    on transient failures; raises after `retries` attempts."""
    params = {"db": "pubmed", "term": term, "retmode": "json",
              "rettype": "count", "tool": TOOL_NAME}
    if email: params["email"] = email
    if api_key: params["api_key"] = api_key
    url = NCBI_ESEARCH + "?" + urllib.parse.urlencode(params)
    last_err = None
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(url, timeout=60) as resp:
                payload = json.loads(resp.read().decode("utf-8"))
            time.sleep(sleep_s)
            res = payload.get("esearchresult", {})
            if "count" not in res:
                raise RuntimeError(f"no count in payload: {payload}")
            return int(res["count"]), url
        except (urllib.error.URLError, urllib.error.HTTPError,
                json.JSONDecodeError, RuntimeError) as e:
            last_err = e
            time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"ESearch failed for {term[:120]!r}: {last_err}")


def fetch_all(queries, email, api_key, sleep_s):
    rows, today, n = [], dt.date.today().isoformat(), len(queries)
    for i, q in enumerate(queries, 1):
        count, url = esearch_count(q["query"], email, api_key, sleep_s=sleep_s)
        rows.append({**q, "count": count, "esearch_url": url, "query_date": today})
        sys.stderr.write(f"[{i:>2}/{n}] {q['name']:<35} {count:>8,}\n")
    return rows


# ---------- Normalization & output ----------

def normalize(rows):
    """Add log10(count+1) and a sample-relative [0,1] norm column."""
    logs = [math.log10(r["count"] + 1) for r in rows]
    mn, mx = min(logs), max(logs)
    span = (mx - mn) or 1.0
    for r, l in zip(rows, logs):
        r["log10_count_p1"] = round(l, 4)
        r["norm_count"] = round((l - mn) / span, 4)
    return rows


def write_csv(rows, path):
    fields = list(rows[0].keys())
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)


def make_lollipop(rows, out_png):
    """Horizontal lollipop, regions sorted ascending within each group,
    groups ordered by first appearance in `rows`. Faint colored bands
    behind each group, group label on the right."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    group_order, seen = [], set()
    for r in rows:
        if r["group"] not in seen:
            group_order.append(r["group"])
            seen.add(r["group"])

    by_g = defaultdict(list)
    for r in rows:
        by_g[r["group"]].append(r)
    for g in by_g:
        by_g[g].sort(key=lambda r: r["count"])

    display = []
    for g in group_order:
        display.extend(by_g[g])

    cmap = plt.get_cmap("tab10")
    cols = {g: cmap(i % 10) for i, g in enumerate(group_order)}

    fig_h = max(7, len(display) * 0.28)
    fig, ax = plt.subplots(figsize=(12, fig_h))
    ys = list(range(len(display)))

    for y, r in zip(ys, display):
        c = cols[r["group"]]
        x = max(r["count"], 1)
        ax.hlines(y, 1, x, color=c, alpha=0.55, lw=1.8)
        ax.plot(x, y, "o", color=c, ms=9, mec="black", mew=0.4)

    ax.set_yticks(ys)
    ax.set_yticklabels([r["name"] for r in display], fontsize=9)
    ax.set_xscale("log")
    ax.set_xlabel("PubMed papers, 2015-2025 (title/abstract, neuro scope, log)",
                  fontsize=10)
    ax.set_title("Neurotransmitter / neuromodulator prevalence in PubMed, 2015-2025",
                 fontsize=12)

    prev, start = None, 0
    xmax = max(r["count"] for r in display) * 2
    for i, r in enumerate(display + [None]):
        cur = r["group"] if r else None
        if cur != prev and prev is not None:
            ax.axhspan(start - 0.5, i - 0.5, color=cols[prev], alpha=0.07, zorder=0)
            mid = (start + i - 1) / 2
            ax.text(xmax, mid, prev, fontsize=10, color=cols[prev],
                    ha="left", va="center", fontweight="bold")
            start = i
        prev = cur

    ax.invert_yaxis()
    ax.grid(axis="x", alpha=0.3, ls=":")
    ax.set_xlim(left=1)
    fig.subplots_adjust(left=0.22, right=0.82, top=0.96, bottom=0.05)
    fig.savefig(out_png, dpi=160, bbox_inches="tight")
    plt.close(fig)


# ---------- Main ----------

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--email", default=None,
                    help="contact email sent to NCBI (recommended)")
    ap.add_argument("--api-key", default=None)
    ap.add_argument("--sleep", type=float, default=0.34)
    ap.add_argument("--out-dir", default=".")
    ap.add_argument("--dry-run", action="store_true",
                    help="print queries; do not call NCBI")
    args = ap.parse_args()

    queries = build_queries(NEUROTRANSMITTERS)
    out = Path(args.out_dir); out.mkdir(parents=True, exist_ok=True)

    with open(out / "queries.json", "w", encoding="utf-8") as f:
        json.dump(queries, f, indent=2)

    if args.dry_run:
        for q in queries:
            print(f"\n=== {q['name']} ({q['group']}) ===")
            print(q["query"])
        return

    rows = fetch_all(queries, args.email, args.api_key, args.sleep)
    rows = normalize(rows)
    write_csv(rows, out / "nts.csv")
    with open(out / "nts.json", "w", encoding="utf-8") as f:
        json.dump(rows, f, indent=2)
    make_lollipop(rows, out / "prevalence.png")

    print(f"\nWrote {out/'nts.csv'}\nWrote {out/'nts.json'}\nWrote {out/'prevalence.png'}")
    top = sorted(rows, key=lambda r: r["count"], reverse=True)[:30]
    print("\nTop 30 by inclusive count, 2015-2025:")
    for i, r in enumerate(top, 1):
        print(f"  {i:>2}. {r['name']:<35} {r['count']:>8,}  ({r['group']})")

if __name__ == "__main__":
    main()
