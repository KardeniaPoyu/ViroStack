"""Small offline result index; never load an entire sequencing or abundance file."""
import argparse
import csv
import html
import json
from pathlib import Path
from urllib.parse import quote


def render(run, title="Virome workflow results", max_rows=20):
    run = Path(run).resolve()
    if not 1 <= max_rows <= 100: raise ValueError("max_rows must be between 1 and 100")
    rows = []
    for path in sorted((run / "results").rglob("*")):
        if not path.is_file(): continue
        relative = path.relative_to(run)
        link = "../" + quote(str(relative))
        rows.append(f'<tr><td><a href="{link}">{html.escape(str(relative))}</a></td><td>{path.stat().st_size:,}</td></tr>')
    record_path = run / "provenance/run.json"
    record = json.loads(record_path.read_text()) if record_path.is_file() else {}
    modules = record.get("scientific_identity", {}).get("modules", {})
    module_text = ", ".join(modules) or "No scientific modules recorded"
    body = f"""<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>{html.escape(title)}</title>
<style>body{{font:16px system-ui;max-width:1050px;margin:3rem auto;padding:0 1.5rem;color:#18313a;background:#fafcfc}}h1{{font-weight:650}}table{{width:100%;border-collapse:collapse}}td,th{{text-align:left;padding:.65rem;border-bottom:1px solid #dbe5e7}}a{{color:#176579}}small{{color:#52666d}}pre{{overflow:auto;background:#eef3f4;padding:1rem}}</style>
<h1>{html.escape(title)}</h1><p>Selected modules: {html.escape(module_text)}</p>
<p><small>Preview and file index only. A file's presence does not establish biological validation.</small></p>
<table><thead><tr><th>Result</th><th>Bytes</th></tr></thead><tbody>{''.join(rows) or '<tr><td>No result files yet.</td><td>—</td></tr>'}</tbody></table>
<p><a href="../logs/">Logs</a> · <a href="../provenance/">Run identity and attempts</a></p>"""
    for path in sorted((run / "results").rglob("*.tsv"))[:12]:
        if not path.is_file(): continue
        with path.open(errors="replace") as handle:
            excerpt = "".join(next(handle, "")[:2000] for _ in range(max_rows + 1))
        body += f"<details><summary>{html.escape(str(path.relative_to(run)))}</summary><pre>{html.escape(excerpt)}</pre></details>"
    body += "</html>"
    destination = run / "report/index.html"
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text(body)
    return destination


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", type=Path, required=True)
    parser.add_argument("--title", default="Virome workflow results")
    parser.add_argument("--max-rows", type=int, default=20)
    args = parser.parse_args()
    render(args.run, args.title, args.max_rows)
