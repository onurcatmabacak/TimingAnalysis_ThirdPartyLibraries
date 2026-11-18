"""Render a self-contained comparison report (HTML + Markdown) per source."""
from __future__ import annotations

import argparse
import html
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from pipeline import io_layout
from pipeline.tool_registry import BY_NAME


def _fmt(v, nd=4):
    if v is None:
        return "—"
    try:
        return f"{float(v):.{nd}g}"
    except Exception:
        return str(v)


def _table(rows, headers):
    out = ["<table><thead><tr>" + "".join(f"<th>{html.escape(h)}</th>" for h in headers) + "</tr></thead><tbody>"]
    for r in rows:
        out.append("<tr>" + "".join(f"<td>{html.escape(str(c))}</td>" for c in r) + "</tr>")
    out.append("</tbody></table>")
    return "\n".join(out)


def _md_table(rows, headers):
    out = ["| " + " | ".join(headers) + " |", "|" + "|".join(["---"] * len(headers)) + "|"]
    for r in rows:
        out.append("| " + " | ".join(str(c) for c in r) + " |")
    return "\n".join(out)


def build(source_key: str) -> dict:
    comp_path = io_layout.OUTPUT_ROOT / "comparison" / source_key / "comparison.json"
    score_path = io_layout.OUTPUT_ROOT / "scores" / source_key / "scores.json"
    if not comp_path.exists():
        from pipeline.compare_qpo_tools import compare
        comp = compare(source_key)
    else:
        comp = json.loads(comp_path.read_text())
    score = json.loads(score_path.read_text()) if score_path.exists() else None
    limits_path = io_layout.OUTPUT_ROOT / "upper_limits" / source_key / "upper_limits.json"
    limits = json.loads(limits_path.read_text()) if limits_path.exists() else None
    product = {}
    p = io_layout.prepared_dir(source_key) / "product.json"
    if p.exists():
        product = json.loads(p.read_text())
    src = comp["source"]
    summary = comp["summary"]
    best = comp["best_fit"]
    out = io_layout.OUTPUT_ROOT / "report" / source_key
    out.mkdir(parents=True, exist_ok=True)

    headers = ["rank", "tool", "family", "detected", "f [Hz]", "sigma", "ΔBIC", "time [s]"]
    rows = [[e["rank"], e["tool"], e["family"], "yes" if e["detected"] else "no",
             _fmt(e["frequency_hz"], 6), _fmt(e["significance_sigma"], 2),
             _fmt(e["delta_bic"], 1), _fmt(e["wall_time_s"], 1)] for e in comp["tools"]]
    score_rows = []
    if score:
        score_rows = [[r["rank"], r["tool"], "yes" if r["matched"] else "no",
                       _fmt(r["frequency_hz"], 6), _fmt(r["abs_df_resolution"], 2),
                       _fmt(r["abs_rms_error"], 3), _fmt(r["wall_time_s"], 1)]
                      for r in score["tools"]]

    md = [f"# Timing report: {src['key']}", ""]
    md += [f"- **object**: {src.get('name') or '—'} ({src.get('class') or '—'})",
           f"- **band / instrument**: {src.get('band') or '—'} / {product.get('instrument') or '—'}",
           f"- **data**: {src.get('n_points')} points, {_fmt(src.get('duration_s'), 4)} s, "
           f"regular={src.get('regular_sampling')}",
           f"- **frequency resolution 1/T**: {_fmt(src.get('frequency_resolution_hz'), 3)} Hz",
           f"- **tools**: {summary['n_tools']}, **detected**: {summary['n_detected']} "
           f"({100 * (summary['detection_fraction'] or 0):.0f}%)",
           f"- **consensus**: {'YES' if summary['consensus'] else 'NO'} — "
           f"weighted mean {_fmt(summary.get('consensus_frequency_hz'), 6)} Hz, "
           f"spread {_fmt(summary.get('consensus_spread_hz'), 3)} Hz, from "
           f"{best['independent_method_families']} independent families "
           f"({', '.join(best['families']) or '—'})",
           f"- **best fit**: {_fmt(best['frequency_hz'], 6)} Hz from **{best.get('reference_tool')}** "
           f"(highest evidence in the cluster)",
           f"- **supporting (not counted)**: {', '.join(summary.get('supporting_tools') or []) or '—'}"]
    if src.get("truth"):
        t = src["truth"]
        md.append(f"- **injected truth**: {_fmt(t.get('qpo_freq_hz'), 6)} Hz, "
                  f"rms={_fmt(t.get('qpo_rms'), 3)}, Q={_fmt(t.get('qpo_q'), 2)}")
    md += ["", "## Tool comparison", "", _md_table(rows, headers)]
    if score_rows:
        md += ["", "## Injection-recovery score", "",
               _md_table(score_rows, ["rank", "tool", "matched", "f [Hz]", "|Δf|/(1/T)", "|Δrms|", "time [s]"])]
    limit_rows = []
    if limits:
        limit_rows = [[r.get("tool"), _fmt(r.get("frequency_hz"), 5),
                       _fmt(r.get("rms_fraction_90"), 4), _fmt(r.get("fwhm_hz"), 3),
                       "yes" if r.get("detected") else "no"]
                      for r in limits.get("results", []) if "error" not in r]
        if limit_rows:
            md += ["", "## 90% upper limits (fractional rms)", "",
                   _md_table(limit_rows, ["tool", "f [Hz]", "rms90", "FWHM [Hz]", "detected"])]
    if comp["disagreements"]:
        md += ["", "## Disagreements", ""]
        for d in comp["disagreements"]:
            md.append(f"- {_fmt(d['frequency_hz'], 5)} Hz: {', '.join(d['tools'])} — {d['reason']}")
    md += ["", "## Caveats", ""]
    for e in comp["tools"]:
        entry = BY_NAME.get(e["tool"])
        if entry and entry.caveat:
            md.append(f"- **{e['tool']}**: {entry.caveat}")
    md += ["", f"![comparison](comparison.png)", ""]
    (out / "report.md").write_text("\n".join(md) + "\n")

    figs = ""
    comp_png = out / "comparison.png"
    if comp_png.exists():
        figs += '<img src="comparison.png" alt="comparison" style="max-width:100%">'
    for e in comp["tools"]:
        f = io_layout.OUTPUT_ROOT / e["tool"] / source_key / "figure.png"
        if f.exists():
            figs += (f'<figure><img src="../../{e["tool"]}/{source_key}/figure.png" '
                     f'style="max-width:760px"><figcaption>{html.escape(e["tool"])}</figcaption></figure>')

    html_doc = f"""<!doctype html>
<html><head><meta charset="utf-8"><title>Timing report: {html.escape(src['key'])}</title>
<style>
body {{ font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif; margin: 2rem auto; max-width: 1100px; color: #0f172a; line-height: 1.5; }}
h1, h2 {{ border-bottom: 1px solid #e2e8f0; padding-bottom: .3rem; }}
table {{ border-collapse: collapse; width: 100%; font-size: .9rem; margin: 1rem 0; }}
th, td {{ border: 1px solid #e2e8f0; padding: .35rem .5rem; text-align: left; }}
th {{ background: #f8fafc; }}
.badge {{ display: inline-block; padding: .15rem .5rem; border-radius: 999px; font-size: .8rem; }}
.yes {{ background: #dcfce7; color: #166534; }} .no {{ background: #f1f5f9; color: #475569; }}
.box {{ background: #f8fafc; border: 1px solid #e2e8f0; border-radius: 8px; padding: 1rem; }}
figure {{ margin: 1rem 0; }} figcaption {{ font-size: .8rem; color: #64748b; }}
</style></head><body>
<h1>Timing report: {html.escape(src['key'])}</h1>
<div class="box">
<p><b>Object:</b> {html.escape(str(src.get('name') or '—'))} ({html.escape(str(src.get('class') or '—'))})<br>
<b>Band / instrument:</b> {html.escape(str(src.get('band') or '—'))} / {html.escape(str(product.get('instrument') or '—'))}<br>
<b>Data:</b> {src.get('n_points')} points, {_fmt(src.get('duration_s'), 4)} s,
regular={src.get('regular_sampling')}, resolution 1/T={_fmt(src.get('frequency_resolution_hz'), 3)} Hz<br>
<b>Tools:</b> {summary['n_tools']} &nbsp; <b>Detected:</b> {summary['n_detected']}
({100 * (summary['detection_fraction'] or 0):.0f}%)<br>
<b>Consensus:</b> <span class="badge {'yes' if summary['consensus'] else 'no'}">
{'YES' if summary['consensus'] else 'NO'}</span>
weighted mean {_fmt(summary.get('consensus_frequency_hz'), 6)} Hz,
spread {_fmt(summary.get('consensus_spread_hz'), 3)} Hz
({best['independent_method_families']} families: {html.escape(', '.join(best['families']) or '—')})<br>
<b>Best fit:</b> {_fmt(best['frequency_hz'], 6)} Hz from {html.escape(str(best.get('reference_tool')))}<br>
<b>Supporting (not counted):</b> {html.escape(', '.join(summary.get('supporting_tools') or []) or '—')}
</div>
<h2>Tool comparison</h2>
{_table(rows, headers)}
<h2>90% upper limits</h2>
{_table(limit_rows, ["tool", "f [Hz]", "rms90", "FWHM [Hz]", "detected"]) if limit_rows else "<p>No upper-limit product.</p>"}
<h2>Figures</h2>
{figs}
<h2>Caveats</h2>
<ul>
{''.join(f"<li><b>{html.escape(e['tool'])}</b>: {html.escape(BY_NAME[e['tool']].caveat)}</li>" for e in comp['tools'] if e['tool'] in BY_NAME)}
</ul>
</body></html>
"""
    (out / "report.html").write_text(html_doc)
    return {"source": source_key, "html": str(out / "report.html"),
            "json": str(comp_path), "consensus": summary["consensus"],
            "frequency_hz": best["frequency_hz"]}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--source", action="append", default=None)
    ap.add_argument("--all", action="store_true")
    args = ap.parse_args()
    keys = list(args.source or [])
    if args.all:
        keys += sorted({p.parent.name for p in io_layout.OUTPUT_ROOT.glob("*/*/qpo_summary.json")})
    if not keys:
        ap.error("pass --source KEY or --all")
    for k in dict.fromkeys(keys):
        try:
            r = build(k)
            print(f"[ok] {k}: {r['html']} (consensus={r['consensus']} f={_fmt(r['frequency_hz'], 5)})")
        except Exception as exc:
            print(f"[fail] {k}: {exc}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
