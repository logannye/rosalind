"""Render an offline review of Second look decisions from a completed analysis."""

from html import escape


_STYLE = """
* {box-sizing:border-box}
body {margin:auto; max-width:66rem; padding:2rem clamp(1rem,4vw,3.5rem);
      color:#182e35; background:#fcfcfa; font:1rem/1.48 system-ui,sans-serif;
      font-variant-numeric:tabular-nums; overflow-wrap:anywhere}
header {display:flex; justify-content:space-between; gap:1rem; align-items:baseline;
        border-top:4px solid #17454b; padding-top:.7rem; color:#17454b}
header strong {letter-spacing:.09em; text-transform:uppercase; font-size:.86rem}
h1,h2 {font-family:Georgia,serif; font-weight:normal; line-height:1.1; letter-spacing:-.025em}
h1 {font-size:clamp(2rem,5vw,3.35rem); margin:1.6rem 0 .45rem}
h2 {margin:0; font-size:1.65rem; break-after:avoid}
p {max-width:85ch; margin:.55rem 0; color:#41565c}
section,footer {margin-top:2rem}
a {color:#00675f; text-underline-offset:.18em}
:focus-visible {outline:3px solid #c56b0a; outline-offset:3px}
dl {display:grid; grid-template-columns:repeat(3,1fr); border-block:1px solid #aabbb9;
    margin:1.4rem 0 1rem; padding:.9rem 0; gap:.7rem}
dl div {display:flex; flex-direction:column; justify-content:space-between}
dt,thead,header,footer {font-size:.88rem}
dd {margin:0; font-size:clamp(1.2rem,4vw,2rem); font-weight:600; line-height:1.25}
.scroll {overflow:auto; margin:1rem 0 .6rem}
table {border-collapse:collapse; width:100%; font-size:.925rem}
th,td {text-align:right; padding:.55rem .65rem; border-bottom:1px solid #d8e0de;
       overflow-wrap:normal; white-space:nowrap}
th:first-child {text-align:left; white-space:normal; overflow-wrap:anywhere; min-width:7rem}
thead {background:#edf2ef}
thead th {white-space:normal}
th {font-weight:600}
tbody tr:hover {background:#f0f5f4}
tr {break-inside:avoid}
.chart .meter {width:27%; font-weight:650}
.track {float:left; width:calc(100% - 5rem); background:#e1e9e7;
        height:.62rem; margin:.4rem .6rem 0 0}
.track i {display:block; height:100%; background:#007568}
.chart td:nth-child(3) i {background:#b46006}
.chart td:nth-child(2) {color:#006459}
.chart td:nth-child(3) {color:#894301}
footer {border-top:1px solid #aabbb9; padding-top:1rem}
code {font-size:.9em; overflow-wrap:anywhere}
@media(max-width:38rem) {
  body {padding-top:1rem}
  header,header strong {font-size:.74rem; letter-spacing:.02em; gap:.4rem}
  th,td {padding:.5rem .4rem; font-size:.81rem}
  th:first-child {min-width:4.6rem}
  .chart th,.chart td {padding-inline:.24rem}
  .chart .meter {width:23%}
  .track {float:none; display:block; width:100%; height:.35rem; margin:0 0 .18rem}
  dt {font-size:.78rem}
}
@media print {
  body {max-width:none; padding:0; font-size:10pt}
  .scroll {overflow:visible}
  table {table-layout:fixed}
  th,td,thead th {font-size:8pt; white-space:normal; overflow-wrap:anywhere; padding:.25rem}
  .track {print-color-adjust:exact}
}
"""


def _table(title, headings, rows, scales=None):
    """Escape all cells. Only the numeric bar lengths contribute to markup."""
    label = escape(title)
    css = ' class="chart"' if scales else ""
    parts = [
        f'<div class="scroll" role="region" aria-label="{label}" tabindex="0">',
        f'<table{css} aria-label="{label}"><thead><tr>',
        *(f'<th scope="col">{escape(h)}</th>' for h in headings),
        "</tr></thead><tbody>",
    ]
    for first, *cells in rows:
        parts.append(f'<tr><th scope="row">{escape(first)}</th>')
        for column, value in enumerate(cells, 1):
            text = f"{value:,}" if isinstance(value, int) else escape(value)
            if scales and column in scales:
                width = 100 * value / max(1, scales[column])
                parts.append(
                    '<td class="meter"><span class="track" aria-hidden="true">'
                    f'<i style="width:{width:.6f}%"></i></span>{text}</td>'
                )
            else:
                parts.append(f"<td>{text}</td>")
        parts.append("</tr>")
    return "".join(parts) + "</tbody></table></div>"


def _examples(rows):
    if not rows:
        return ""
    cells = [
        (
            f"{r['contig']}:{r['pos']} {r['ref']}>{r['alt']}",
            r["policy"],
            r["transition"],
            r["decision"],
            r["basis"],
            r["depth"],
            r["alt_count"],
            r["forward"],
            r["reverse"],
        )
        for r in rows
    ]
    headings = ("SNV", "Policy", "Change", "Decision", "Basis", "Depth", "ALT", "Fwd", "Rev")
    return f"""<section><h2>Examples to review</h2>
<p>Showing {len(rows):,} changed or unresolved decisions at one-based positions.
Fwd and Rev count ALT observations by strand. A dot means the exact count is unknown.</p>
{_table("Examples to review", headings, cells)}
<a href="decisions.tsv">Open decisions.tsv</a></section>"""


def render(summary: dict, examples: list[dict]) -> str:
    """Compare each policy with the first one over the same measured loci."""
    sample = escape(summary["sample"])
    policies = summary["policies"]
    baseline = escape(policies[0]["name"])
    loci = summary["loci"]
    total = 3 * loci
    k = summary["retain_alt"]
    if summary.get("targeted"):
        retention = (
            f"The archive retains joint counts at {summary['detailed_loci']:,} loci "
            "where summaries left a decision open for the policies selected during capture."
        )
    elif k is None:
        retention = "The archive contains only summary counts and histograms."
    elif k == 0:
        retention = "The archive retains joint counts at every measured locus."
    else:
        retention = (
            f"The archive retains joint counts at {summary['detailed_loci']:,} loci "
            f"where at least one ALT had {k:,} or more original observations."
        )
    coverage = (
        f"The focused table keeps every policy for any ALT that passed or remains unresolved. "
        f"It omits {summary['omitted_all_fail_alts']:,} ALTs that failed every policy. "
        "All totals below include those ALTs."
        if summary.get("focused")
        else "The full table includes every tested ALT under every policy."
    )
    next_step = (
        "Recount the listed loci from the original reads under the new rules. "
        "Each unresolved locus appears once across all policies."
        if summary["remeasure_loci"]
        else "The list is empty. Saved evidence settled all screening decisions."
    )
    scales = {i: max(p[key] for p in policies) for i, key in enumerate(("pass", "unresolved"), 1)}
    outcomes = _table(
        "Screen outcomes",
        ("Policy", "Pass", "Unresolved", "Fail", "Exact counts"),
        [(p["name"], p["pass"], p["unresolved"], p["fail"], p["exact"]) for p in policies],
        scales,
    )
    changes = _table(
        "Changes from baseline",
        ("Policy", "Gained", "Lost", "Still pass", "Still fail", "Unresolved"),
        [
            (p["name"], p["gained"], p["lost"], p["stable_pass"], p["stable_fail"], p["unresolved"])
            for p in policies
        ],
    )
    rules = _table(
        "Inclusive screening thresholds",
        ("Policy", "BQ", "MAPQ", "Depth", "ALT", "ALT per strand", "ALT fraction"),
        [
            (
                p["name"],
                p["bq"],
                p["mapq"],
                p["min_depth"],
                p["min_alt"],
                p["min_strand"],
                p["min_fraction"],
            )
            for p in policies
        ],
    )
    return f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'; base-uri 'none'">
<title>SNV screen review · {sample} · Rosalind</title><style>{_STYLE}</style></head>
<body><header><strong>Rosalind / Second look</strong><span>Research use only</span></header>
<main><h1>SNV screen review</h1>
<strong>{"Partial review · more evidence needed" if summary["remeasure_loci"] else "Complete for the measured positions"}</strong>
<p>Sample <strong>{sample}</strong> · {len(policies):,} screening policies · Baseline <strong>{baseline}</strong></p>
<dl><div><dt>Measured loci</dt><dd>{loci:,}</dd></div>
<div><dt>ALTs per policy</dt><dd>{total:,}</dd></div>
<div><dt>Loci to recount</dt><dd>{summary["remeasure_loci"]:,}</dd></div></dl>
<p>Each policy tests all three non-reference bases at every measured locus.
{coverage} These technical screens describe read support. They do not establish genotypes or clinical findings.</p>
<section><h2>Screen outcomes</h2>
<p>Pass, unresolved and fail sum to {total:,} per policy.
Each bar column uses its own scale from zero to its largest count.</p>
{outcomes}
<p>Exact counts include ALTs with known depth and strand counts. Bounds can settle a decision
even when counts are uncertain. Unresolved means these bounds allow either outcome.</p>
<p><a href="remeasure.bed">Remeasurement list (BED)</a> · {next_step}</p></section>
<section><h2>Changes from {baseline}</h2>
<p>Gained ALTs now pass. Lost ALTs previously passed and now fail.
A higher ALT fraction can result from losing other reads.</p>
{changes}</section>
{_examples(examples)}
<section><h2>Screening thresholds</h2>
<p>All minima are inclusive. BQ is base quality and MAPQ is mapping quality.
ALT fraction divides ALT observations by callable depth.</p>
{rules}</section>
<section><h2>Evidence and scope</h2>
<p>{summary["zero_depth_loci"]:,} of {loci:,} measured loci had zero callable depth at baseline.
They remain in the totals. Unmeasured loci fall outside this review.</p>
<p>{retention} Each read counts separately, including overlapping mates.
Changing the sample, reference or read filters beyond the saved evidence requires new measurements.</p></section>
</main><footer><a href="decisions.tsv">decisions.tsv</a> · <a href="summary.json">summary.json</a>
<p>Archive SHA-256 <code>{escape(summary["archive_sha256"])}</code></p>
<p>Keep this report and its linked files under the same access controls as the source data.</p>
</footer></body></html>"""
