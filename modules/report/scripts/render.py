"""Small offline result index; never load an entire sequencing or abundance file."""

import argparse
import html
import json
import os
import sys
from collections import Counter
from pathlib import Path
from urllib.parse import quote


REPO = Path(__file__).resolve().parents[3]
if __package__ in {None, ""}:
    sys.path.insert(0, str(REPO / "workflow/scripts"))
from control.run_layout import landing_page  # noqa: E402


def read_json(path):
    if not path.is_file() or path.is_symlink():
        return {}
    try:
        value = json.loads(path.read_text())
    except (OSError, ValueError):
        return {}
    return value if isinstance(value, dict) else {}


def declared_state(record):
    """The state a producer wrote: ``state`` (lib/states.py, catalogs) or ``status`` (extensions, MAGs)."""
    for key in ("state", "status"):
        value = record.get(key)
        if isinstance(value, str) and value:
            return value
    return None


def is_status_file(path):
    """``status.json`` and the per-sample or per-step ``*.status.json`` / ``*_status.json`` records."""
    return path.name == "status.json" or path.name.endswith((".status.json", "_status.json"))


def link(path, destination, label=None):
    label = str(path) if label is None else str(label)
    if not path.is_file() or path.is_symlink():
        return html.escape(label)
    href = quote(os.path.relpath(path, destination.parent))
    return f'<a href="{html.escape(href, quote=True)}">{html.escape(label)}</a>'


def label_for(path, run):
    """Run-relative label, or the absolute path for files outside the run (e.g. a frozen release)."""
    try:
        return str(path.relative_to(run))
    except ValueError:
        return str(path)


def table(headers, rows, empty):
    head = "".join(f"<th>{html.escape(item)}</th>" for item in headers)
    cells = "".join("<tr>" + "".join(f"<td>{item}</td>" for item in row) + "</tr>" for row in rows)
    if not cells:
        cells = f'<tr><td colspan="{len(headers)}">{html.escape(empty)}</td></tr>'
    return f"<table><thead><tr>{head}</tr></thead><tbody>{cells}</tbody></table>"


def independent_destination(run, output_dir):
    raw = Path(output_dir).expanduser()
    if not raw.is_absolute():
        raise ValueError("--output-dir must be an absolute path to a new directory")
    destination = raw.resolve()
    if raw.exists() or raw.is_symlink():
        raise ValueError("--output-dir already exists; choose a new directory")
    for protected in (run, REPO):
        if destination == protected or protected in destination.parents or destination in protected.parents:
            raise ValueError("--output-dir must be separate from the source run and code tree")
    return destination / "index.html"


def render(run, title="Virome workflow results", max_rows=20, output_dir=None):
    run = Path(run).resolve()
    if not run.is_dir():
        raise ValueError("Run directory is missing")
    if not 1 <= max_rows <= 100:
        raise ValueError("max_rows must be between 1 and 100")
    destination = independent_destination(run, output_dir) if output_dir is not None else run / landing_page()
    results = run / "results"
    result_files = [path for path in sorted(results.rglob("*")) if path.is_file() and not path.is_symlink()]
    record = read_json(run / "provenance/run.json")
    identity = record.get("scientific_identity", {})
    identity = identity if isinstance(identity, dict) else {}
    modules = identity.get("modules", {})
    modules = modules if isinstance(modules, dict) else {}
    latest_path = run / "provenance/latest-attempt.json"
    latest = read_json(latest_path)
    attempt_id = latest.get("attempt")
    attempt_path = run / "provenance/attempts" / str(attempt_id) / "record.json" if attempt_id else None
    attempt = read_json(attempt_path) if attempt_path else {}
    latest_state = latest.get("state") or "unknown"
    attempt_state = attempt.get("state") or "unknown"
    if latest_state != "unknown" and latest_state == attempt_state:
        attempt_summary = latest_state
    else:
        attempt_summary = "unknown (incomplete or conflicting attempt records)"

    products_path = run / "provenance/products.json"
    products = read_json(products_path)
    recorded = products.get("files", {})
    recorded = recorded if isinstance(recorded, dict) else {}
    present = {str(path.relative_to(run)) for path in result_files}
    missing = sorted(relative for relative in recorded if relative not in present)
    unrecorded = sorted(present - set(recorded))
    receipt_state = "available" if products else "missing or unreadable"
    product_note = (
        f"Product receipt {receipt_state}; lists {len(recorded)} files; {len(missing)} missing; "
        f"{len(unrecorded)} present without a receipt entry. Content hashes were not rechecked."
    )

    module_rows = []
    for name in sorted(modules):
        status_path = results / name / "status.json"
        declared = declared_state(read_json(status_path))
        if declared:
            source = link(status_path, destination, str(status_path.relative_to(run)))
        else:
            # No module-level record: summarise the producers' own per-sample or per-step records.
            nested = [
                path for path in result_files if is_status_file(path) and results / name in path.parents
            ]
            states = Counter(declared_state(read_json(path)) or "unknown" for path in nested)
            declared = ", ".join(f"{state} ({count})" for state, count in sorted(states.items()))
            declared = declared or "unknown (no readable module status file)"
            source = f"{len(nested)} status files under results/{html.escape(str(name))}/" if nested else "—"
        module_rows.append((html.escape(str(name)), html.escape(str(declared)), source))
    result_rows = [
        (link(path, destination, str(path.relative_to(run))), html.escape(f"{path.stat().st_size:,}"))
        for path in result_files
    ]
    status_rows = []
    for path in result_files:
        if is_status_file(path):
            declared = declared_state(read_json(path)) or "unknown"
            status_rows.append(
                (link(path, destination, str(path.relative_to(run))), html.escape(str(declared)))
            )
    missing_rows = [(html.escape(relative),) for relative in missing]

    log_files = [
        path
        for root in (run / "logs", run / "provenance/attempts")
        for path in sorted(root.rglob("*"))
        if path.is_file()
        and not path.is_symlink()
        and (root == run / "logs" or "logs" in path.relative_to(root).parts)
    ]
    log_rows = [(link(path, destination, str(path.relative_to(run))),) for path in log_files[:100]]
    provenance_files = [run / "provenance/run.json", latest_path, products_path]
    if attempt_path:
        provenance_files.extend((attempt_path, attempt_path.with_name("effective-config.json")))
    release = attempt.get("release")
    if isinstance(release, str) and release:
        provenance_files.append(Path(release) / "release.json")
    provenance_rows = [
        (link(path, destination, label_for(path, run)),)
        for path in provenance_files
        if path.is_file() and not path.is_symlink()
    ]
    references = [
        REPO / "docs/references/README.md",
        REPO / "resources/databases/registry.yaml",
        REPO / "docs/modules/README.md",
        REPO / "docs/usage/results.md",
    ]
    reference_rows = [
        (link(path, destination, str(path.relative_to(REPO))),)
        for path in references
        if path.is_file() and not path.is_symlink()
    ]
    databases = identity.get("databases", {})
    databases = databases if isinstance(databases, dict) else {}
    database_rows = []
    for name, value in sorted(databases.items()):
        details = value if isinstance(value, dict) else {}
        database_rows.append(
            (
                html.escape(str(name)),
                html.escape(str(details.get("version", "unknown"))),
                html.escape(str(details.get("content_identity", "unknown"))),
            )
        )

    body = [
        f"""<!doctype html><html lang="en"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>{html.escape(title)}</title>
<style>body{{font:16px system-ui;max-width:1050px;margin:3rem auto;padding:0 1.5rem;color:#18313a;background:#fafcfc}}h1{{font-weight:650}}h2{{margin-top:2rem}}table{{width:100%;border-collapse:collapse}}td,th{{text-align:left;padding:.65rem;border-bottom:1px solid #dbe5e7}}a{{color:#176579}}small{{color:#52666d}}pre{{overflow:auto;background:#eef3f4;padding:1rem}}</style>
<h1>{html.escape(title)}</h1><p>Selected modules: {html.escape(', '.join(modules) or 'unknown')}</p>
<p>Latest attempt: {html.escape(str(attempt_summary))}. Latest journal: {html.escape(str(latest_state))}; attempt record: {html.escape(str(attempt_state))}.</p>
<p><small>Preview of files and recorded states only. Missing, not_run, failed and unknown are distinct; no scientific result is inferred from file presence. {html.escape(product_note)}</small></p>
<h2>Selected module status</h2>""",
        table(
            ("Module", "Declared state", "Status file"),
            module_rows,
            "No selected modules recorded; status unknown.",
        ),
        "<h2>Available result files</h2>",
        table(("Result", "Bytes"), result_rows, "No result files yet."),
        "<h2>Declared result states</h2>",
        table(("Status file", "Declared state"), status_rows, "No readable status files found."),
        "<h2>Receipt entries missing on disk</h2>",
        table(("Recorded path",), missing_rows, "No missing receipt-listed files observed."),
        "<h2>Logs</h2>",
        table(("Log file",), log_rows, "No log files found."),
        f"<p><small>Showing {min(len(log_files), 100)} of {len(log_files)} log files.</small></p>",
        "<h2>Run provenance</h2>",
        table(("File",), provenance_rows, "No provenance files found."),
        "<h2>Recorded reference identities</h2>",
        table(
            ("Resource", "Version", "Content identity"),
            database_rows,
            "No reference identities recorded; source unknown.",
        ),
        "<h2>Reference and result documentation</h2>",
        table(("File",), reference_rows, "No bundled documentation files found."),
    ]
    for path in [item for item in result_files if item.suffix == ".tsv"][:12]:
        with path.open(errors="replace") as handle:
            excerpt = "".join(next(handle, "")[:2000] for _ in range(max_rows + 1))
        body.append(
            f"<details><summary>{html.escape(str(path.relative_to(run)))}</summary><pre>{html.escape(excerpt)}</pre></details>"
        )
    body.append("</html>")
    destination.parent.mkdir(parents=True, exist_ok=output_dir is None)
    if output_dir is None:
        destination.write_text("".join(body))
    else:
        with destination.open("x") as handle:
            handle.write("".join(body))
    return destination


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", type=Path, required=True)
    parser.add_argument(
        "--output-dir",
        type=Path,
        help="New directory outside the source run and code tree for a read-only preview",
    )
    parser.add_argument("--title", default="Virome workflow results")
    parser.add_argument("--max-rows", type=int, default=20)
    args = parser.parse_args()
    render(args.run, args.title, args.max_rows, args.output_dir)


if __name__ == "__main__":
    main()
