"""HTML reports for a standalone run and the full pipeline."""
from __future__ import annotations

import base64
import html
from pathlib import Path
from urllib.parse import quote

import pandas as pd

from . import __version__, manifest
from .io_utils import staged


_CSS = ("body{font-family:Arial,Helvetica,sans-serif;max-width:1100px;margin:24px auto;padding:0 16px;color:#222;overflow-wrap:anywhere}"
        ".table-wrap{overflow-x:auto;max-width:100%;margin:8px 0 20px}"
        "table.t{border-collapse:collapse;font-size:14px;width:100%;font-variant-numeric:tabular-nums}"
        "table.t th,table.t td{border-bottom:1px solid #ddd;padding:6px 8px;text-align:right;vertical-align:top;white-space:nowrap}"
        "table.t td:first-child,table.t th:first-child{text-align:left}h2{margin-top:32px}"
        "table.t td{white-space:normal;min-width:6ch}table.t td:nth-child(2){min-width:14ch}"
        "img{max-width:100%;height:auto}a{color:#15588a}p,li{line-height:1.5}"
        "h1,h2{color:#193759}nav{padding:12px 0;border-block:1px solid #cddce5}"
        ".outputs{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,16rem),1fr));gap:12px}"
        ".outputs section{padding:0 14px;background:#f3f7fa}.outputs ul{padding-left:18px}")


def _table(df: pd.DataFrame, max_rows: int = 40) -> str:
    if df is None or df.empty:
        return "<p><i>none</i></p>"
    table = df.head(max_rows).to_html(index=False, border=0, classes="t", float_format=lambda v: f"{v:.4g}")
    return f'<div class="table-wrap" tabindex="0">{table}</div>'


def write_report(outdir: Path, cfg: dict, inputs: pd.DataFrame, table: pd.DataFrame, refs: pd.DataFrame,
                 contigs: pd.DataFrame, bar_png: Path, sankeys: list[Path], resources: pd.DataFrame) -> Path:
    img = base64.b64encode(bar_png.read_bytes()).decode() if bar_png.exists() else ""
    frac = table[["sample", "reads_used"] + [c for c in table.columns if c.startswith("frac_")]].copy()
    for c in frac.columns:
        if c.startswith("frac_"):
            frac[c] = (100 * frac[c]).round(2)
    frac.columns = [c.replace("frac_", "% ") for c in frac.columns]
    cat_counts = contigs.groupby("category").agg(contigs=("contig", "size"), total_bp=("length", "sum")) \
        .reset_index().sort_values("contigs", ascending=False)
    links = "".join(f'<li><a href="{quote(p.relative_to(outdir).as_posix())}">{html.escape(p.stem)}</a></li>'
                    for p in sankeys)
    markers = ('<li><a href="tables/marker_cross_check.tsv">Marker cross-check</a></li>'
               if cfg.get("references", {}).get("its_fasta") or cfg.get("references", {}).get("euk_markers") else "")
    page = f"""<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>unclassified-meta report</title>
<style>{_CSS}</style></head><body>
<h1>unclassified-meta report</h1>
<nav><a href="#outputs">Output files</a> · <a href="#workflow">Workflow DAG</a> ·
<a href="#sankey">Sankey diagrams</a> · <a href="#results">Results</a></nav>
<p>Mode <b>{cfg['mode']}</b>, assembler <b>{html.escape(str(cfg.get('_assembler', '')))}</b>,
subsample {cfg['subsample'] if cfg['subsample'] else 'all reads'} per sample, contigs &ge; {cfg['min_contig_len']} bp,
layer order {html.escape(', '.join(cfg['priority']))}. unclassified-meta {__version__}.</p>
<h2 id="outputs">Output files</h2>
<div class="outputs"><section><h3>Follow the reads</h3><ul>
<li><a href="tables/input_summary.tsv">Input and unclassified totals</a></li>
<li><a href="tables/read_category_by_sample.tsv">Counts and shares by sample</a></li>
<li><a href="unclassified_reads/">All unclassified FASTQ files</a></li>
</ul></section><section><h3>Check the evidence</h3><ul>
<li><a href="tables/reference_by_sample.tsv">Closest reference hits</a></li>
<li><a href="contigs/contigs.fa">Contig sequences</a> · <a href="tables/contig_names.tsv">Original IDs</a></li>
<li><a href="tables/contig_category.tsv">Labels and alignments</a> · <a href="tables/contig_counts.tsv">Counts</a></li>
{markers}</ul></section><section><h3>Reproduce the run</h3><ul>
<li><a href="samplesheet.used.tsv">Samples</a> · <a href="config.used.yaml">Settings</a> · <a href="references.used.json">References</a></li>
<li><a href="tables/resources.tsv">Time and memory</a> · <a href="logs/pipeline.log">Command log</a></li>
<li><a href="MANIFEST.json">Checksums of analysis files</a></li>
</ul></section></div>
{_DAG}
<p>Each read pair or single read counts once. Classified fragments contribute to the input totals.
Only the selected unclassified fragments enter assembly and mapping back to the contigs.</p>
<h2 id="results">1. Input reads</h2><p>One row per sample. Total = classified + below threshold + no hit. Tables preview up to 40 rows.</p>{_table(inputs)}
<h2>2. What the unclassified reads are</h2>
<img src="data:image/png;base64,{img}" alt="stacked bar chart">
<p><a href="figures/read_categories.png">PNG</a> · <a href="figures/read_categories.pdf">PDF</a> ·
<a href="figures/read_categories.svg">SVG</a> · <a href="tables/read_category_by_sample.tsv">Sample counts</a> ·
<a href="tables/resources.tsv">Resources</a> · <a href="logs/pipeline.log">Run log</a></p>
<h3 id="sankey">Sankey diagrams (interactive)</h3>
<p>Open <b>sankey_all_samples</b> for pooled counts or a sample ID for one library.
Hover over a band for the fragment count. Category percentages use unclassified fragments as the denominator.
After subsampling, the diagram scales each sample to its full unclassified count. Reference hits indicate sequence similarity.
Plotly loads over the internet.</p><ul>{links}</ul>
<p>In the <a href="tables/read_category_by_sample.tsv">category table</a>, n_ counts observed fragments,
frac_ divides by reads used and est_ scales to all unclassified fragments.</p>
<h2>3. Read categories per sample (% of reads used)</h2>{_table(frac)}
<h2>4. Top reference hits (pooled)</h2>
{_table(refs.sort_values('reads_pooled', ascending=False)[['category', 'best_hit_title', 'n_contigs', 'pct_of_reads_used_pooled', 'blastn_identity', 'tblastx_identity', 'diamond_identity']] if not refs.empty else refs)}
<h2>5. Contigs per category</h2>{_table(cat_counts)}
<h2>6. Time and memory</h2><p>Wall time uses minutes:seconds or hours:minutes:seconds. For example, 0:02.80 means 2.80 seconds. Peak memory is in GiB.</p>{_table(resources)}
<p>Full tables are in <code>tables/</code>; figures in <code>figures/</code>; the log is <code>logs/pipeline.log</code>.</p>
</body></html>"""
    out = outdir / "report.html"
    with staged(out) as tmp:
        tmp.write_text(page, encoding="utf-8")
    return out


def _pipeline_reads(completed: dict[str, Path]) -> pd.DataFrame:
    """Only use summaries from steps that completed during this invocation."""
    measurements = []
    classified = {"classified_reads": "Classified", "unclassified_reads": "Unclassified"}
    assembly = {"reads_used": "Assembly input"}
    if "classify-reads" not in completed:
        assembly = {**classified, **assembly}
    sources = {
        "preprocess": ("preprocess_summary.tsv", {"raw_reads": "Raw", "clean_reads": "After QC"}),
        "classify-reads": ("classify_summary.tsv", classified),
        "run": ("tables/input_summary.tsv", assembly),
    }
    for step, (filename, metrics) in sources.items():
        if step not in completed:
            continue
        folder = completed[step]
        path = folder / filename
        if not manifest.is_generated(folder):
            if path.exists():
                raise manifest.ManifestError(f"{path} is missing its producer manifest")
            continue
        # Check just the consumed summary, not every FASTQ in a large cohort.
        manifest.verify_consumed([path], "read summary")
        frame = pd.read_csv(path, sep="\t", keep_default_na=False, dtype={"sample": str})
        for key, label in metrics.items():
            measurements.extend((sample, label, count) for sample, count in zip(frame["sample"], frame[key]))
    return pd.DataFrame(measurements, columns=["sample", "metric", "count"])


def _publish_figure(root: Path, name: str, tables: dict[str, pd.DataFrame]) -> list[str]:
    from . import pipeline_figure

    folder = root / "figures" / name
    inputs = folder / "input"
    label = name.replace("_", " ")
    manifest.begin(folder, label)
    manifest.begin(inputs, label + " data")
    for filename, frame in tables.items():
        with staged(inputs / filename) as tmp:
            frame.to_csv(tmp, sep="\t", index=False)
    manifest.seal(inputs, tables, {"step": label + " data"})
    with staged(folder / "render.py") as tmp:
        tmp.write_bytes(Path(pipeline_figure.__file__).read_bytes())
    files = ["input/" + f for f in [*tables, manifest.NAME]] + ["render.py"]
    files.extend(pipeline_figure.render(inputs, folder))
    manifest.seal(folder, files, {"step": label})
    manifest.verify(folder)
    return [f"figures/{name}/{f}" for f in files + [manifest.NAME]]


def _publish_dag(root: Path, rows: list[tuple]) -> list[str]:
    nodes = pd.DataFrame(rows, columns=["id", "column", "row", "label", "detail", "parents"])
    return _publish_figure(root, "workflow_dag", {"nodes.tsv": nodes})


def write_run_dag(root: Path, inputs: pd.DataFrame, n_contigs: int) -> list[str]:
    def count(key):
        return f"{inputs[key].sum():,}"

    return _publish_dag(root, [
        ("input", 0, 0, "Input", count("total_reads"), ""),
        ("split", 1, 0, "Read status", "Per sample", "input"),
        ("called", 2.5, .52, "Classified", count("classified_reads"), "split"),
        ("extract", 2, -.52, "Unclassified", count("unclassified_reads"), "split"),
        ("assemble", 3, -.52, "Assembly in", count("reads_used"), "extract"),
        ("count", 4, -.52, "Map back", f"{n_contigs:,} contigs", "assemble"),
        ("report", 5, 0, "Report", "Tables + plots", "called count"),
    ])


_DAG = """<h2 id="workflow">Workflow DAG</h2>
<a href="figures/workflow_dag/dag.svg"><img src="figures/workflow_dag/dag.png"
alt="Workflow dependencies. Read the two branches from left to right."></a>
<p><a href="figures/workflow_dag/dag.pdf">PDF</a> · <a href="figures/workflow_dag/dag.svg">SVG</a> ·
<a href="figures/workflow_dag/dag.png">PNG</a> · <a href="figures/workflow_dag/input/nodes.tsv">Steps and dependencies</a></p>"""


# Only link the named products of completed steps. A resumed folder may contain older analyses.
_PRODUCTS = {
    "preprocess": ("preprocess_summary.tsv", "Reads retained after filtering"),
    "classify-reads": ("classify_summary.tsv", "Read assignments after thresholds"),
    "control-reads": ("control_samples.tsv", "Negative control samples"),
    "control-classify": ("reports.tsv", "Negative control assignments"),
    "control-summary": ("control_summary.tsv", "Threshold calibration"),
    "run": ("report.html", "Read categories and Sankey diagrams"),
    "contig-bin": ("contig_bins.tsv", "Contig groups"),
    "panel-build": ("features.tsv", "Panel features"),
    "panel-quant": ("ledger.tsv", "Assigned, ambiguous and unmapped fragments"),
    "panel-taxonomy": ("panel_taxonomy.tsv", "Taxonomic support for each feature"),
    "taxa-table": ("counts.tsv", "Classifier counts"),
    "taxa-uncertainty": ("assignment_support.tsv", "Support for each assignment"),
    "bleed-floor": ("bleed_by_group.tsv", "Possible leakage across samples"),
    "detection": ("detection_summary.tsv", "Evidence for presence"),
    "da-robustness": ("robustness_summary.tsv", "Agreement across analyses"),
    "da": ("ancombc2_results.tsv", "Differences between groups"),
}


def _product_link(step: str, folder: Path, rel: str) -> str:
    if step.startswith("taxa-table-") and step.endswith("-em"):
        filename, title = "merged/reconciliation.tsv", "Check the merged counts"
    else:
        filename, title = next((v for k, v in _PRODUCTS.items() if step == k or step.startswith(k + "-")), ("", ""))
    if filename and (folder / filename).is_file():
        return f'<a href="{quote(rel)}/{filename}">{title}</a>'
    return ""


def write_pipeline_report(root: Path, cfg: dict, steps: pd.DataFrame) -> list[str]:
    """Publish the full run index, including partial runs and resumes."""
    completed = {r.step: Path(r.outdir) for r in steps.itertuples() if r.status == "completed"}
    reads = _pipeline_reads(completed)
    files = _publish_figure(root, "pipeline_overview", {
        "steps.tsv": steps.drop(columns="outdir"), "reads.tsv": reads,
    })
    base = "figures/pipeline_overview"
    done = set(steps.loc[steps.status == "completed", "stage"])
    files.extend(_publish_dag(root, [
        ("qc", 0, 0, "1  Filter", "Clean reads" if "1_preprocess" in done else "Skipped", ""),
        ("classify", 1, 0, "2  Classify", "Per read" if "2_classify" in done else "Skipped", "qc"),
        ("calls", 2.5, .52, "Read calls", "Classifier" if "2_classify" in done else "Skipped", "classify"),
        ("run", 2, -.52, "3  Assemble", "Unclassified" if "3_assemble" in done else "Skipped", "classify"),
        ("panel", 3, -.52, "4  Panel", "Count reads" if "4_panel" in done else "Skipped", "run"),
        ("merge", 4, 0, "4  Merge", "Taxon counts" if "4_panel" in done else "Skipped", "calls panel"),
        ("stats", 5, 0, "5  Statistics", "Group tests" if "5_stats" in done else "Skipped", "merge"),
    ]))

    rows = []
    for r in steps.itertuples():
        product = ""
        name = html.escape(r.step)
        if r.status == "completed":
            rel = Path(r.outdir).relative_to(root).as_posix()
            product = _product_link(r.step, Path(r.outdir), rel)
            name = f'<a href="{quote(rel)}/">{name}</a>'
        elapsed = f"{r.elapsed_seconds:,.3f}" if r.status == "completed" else "&mdash;"
        rows.append(f"<tr><td>{html.escape(r.stage)}</td><td>{name}</td>"
                    f"<td>{html.escape(r.status)}</td><td>{product}</td><td>{elapsed}</td></tr>")
    totals = ""
    if not reads.empty:
        totals = "<h2>Reads or read pairs</h2>" + _table(
            reads.groupby("metric", sort=False, as_index=False)["count"].sum())
        totals += f'<p>Counts overlap across steps. <a href="{base}/input/reads.tsv">Counts by sample</a></p>'
    page = f"""<!doctype html><html lang="en"><head><meta charset="utf-8">
<title>Pipeline results</title><meta name="viewport" content="width=device-width, initial-scale=1">
<style>{_CSS}</style></head><body><h1>Pipeline results</h1>
<p>{html.escape(cfg['domain'])} · {html.escape(cfg['mode'].upper())} · unclassified-meta {__version__}</p>
<p><a href="full_pipeline_summary.tsv">Step times (TSV)</a> ·
<a href="logs/full_pipeline.log">Execution log</a> · <a href="config.full.used.yaml">Configuration</a></p>
<nav><a href="#workflow">Workflow DAG</a> · <a href="#outputs">Results by step</a> · <a href="#resources">Time and read counts</a></nav>
{_DAG}
<p>Classified fragments contribute directly to taxon counts. Unclassified fragments go through assembly and panel counting.
The two branches meet before group tests. Dashed steps were skipped in this invocation.</p>
<h2 id="outputs">Results by step</h2>
<p>Select a step to browse its folder. The <b>Open first</b> column links to the main result. G denotes genus and S denotes species.</p>
<div class="table-wrap" tabindex="0"><table class="t"><thead><tr><th>Stage</th><th>Step and output</th>
<th>Status</th><th>Open first</th><th>Seconds</th></tr></thead><tbody>{''.join(rows)}</tbody></table></div>
<h2 id="resources">Elapsed time and read counts</h2>
<img src="{base}/overview.png" alt="Stage durations and available read counts">
<p><a href="{base}/overview.pdf">PDF</a> · <a href="{base}/overview.svg">SVG</a> ·
<a href="{base}/overview.png">PNG</a></p>{totals}</body></html>"""
    with staged(root / "full_pipeline_report.html") as tmp:
        tmp.write_text(page, encoding="utf-8")
    return ["full_pipeline_report.html", *files]
