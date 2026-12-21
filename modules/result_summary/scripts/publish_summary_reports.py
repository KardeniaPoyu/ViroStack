"""Publish the four old report paths and the summary status after the annotation view.

Each old report file is a byte copy of the product of the module that now writes it, kept for one
release (owner decision 2026-12-21); a branch without a copy is written as its empty header.
"""

import argparse
import json
import shutil
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "workflow/scripts"))
from catalogs.common import table  # noqa: E402
from compatibility_view import LAYOUT  # noqa: E402
from control.module_api import load_api  # noqa: E402
from lib.atomic_json import atomic_json  # noqa: E402
from lib.content_hash import file_sha256  # noqa: E402
from lib.contracts import read_json  # noqa: E402
from lib.report_output import stage_report  # noqa: E402
from lib.states import COMPLETED, DISABLED, EMPTY_CANDIDATES  # noqa: E402
from lib.tables import read_legacy_tsv  # noqa: E402


def check_copies(copies, layout=None):
    layout = read_json(LAYOUT) if layout is None else layout
    if not isinstance(copies, dict) or not copies.keys() <= layout["report_files"].keys():
        raise ValueError("Report copies must be keyed by report branch")
    for branch, files in copies.items():
        if not isinstance(files, dict) or sorted(files) != sorted(layout["report_files"][branch]):
            raise ValueError(f"{branch}: report copies must name {', '.join(layout['report_files'][branch])}")


# Branches with an imported input keep the old calculation (open owner question 3 of
# docs/development/roadmap/goal-refactor-merge.md): the modules that now write them read products only.
RECOMPUTED_WRITERS = {
    "lifestyle": ("legacy_lifestyle_report", "summarize_lifestyle"),
    "host": ("legacy_host_report", "summarize_host"),
}


def write_reports(
    out, legacy_status, copies=None, *, ready=False, recomputed=(), annotation=(), abundance=()
):
    """Copy the selected branches' products, write the other branches' headers, then the status.

    A copied or recomputed branch is `completed` when the catalog and the abundance table have rows,
    otherwise `empty_candidates`, as the old writer recorded it; any other branch is `disabled`.
    """
    layout = read_json(LAYOUT)
    copies = {} if copies is None else copies
    check_copies(copies, layout)
    if set(recomputed) & copies.keys() or not set(recomputed) <= RECOMPUTED_WRITERS.keys():
        raise ValueError("A report branch is either copied or recomputed")
    status = dict(legacy_status)
    with stage_report(out, "status.json") as stage:
        for branch, names in layout["report_files"].items():
            selected = branch in copies or branch in recomputed
            if branch in recomputed and ready:
                api, function = RECOMPUTED_WRITERS[branch]
                getattr(load_api(REPO, api), function)(annotation, abundance, stage)
            for name in names:
                if branch in recomputed and ready:
                    continue
                if branch in copies:
                    source = Path(copies[branch][name])
                    digest = file_sha256(source)
                    shutil.copyfile(source, stage / name)
                    if file_sha256(stage / name) != digest or file_sha256(source) != digest:
                        raise ValueError(f"{source}: changed while it was copied to {name}")
                else:
                    table(stage / name, layout["empty_tables"][name], [])
            status[branch] = (COMPLETED if ready else EMPTY_CANDIDATES) if selected else DISABLED
        (stage / "status.json").write_text(json.dumps(status, indent=2) + "\n")


def validate_handoff(path, out, inputs=()):
    target = path.resolve()
    protected = {Path(item).resolve() for item in inputs if item}
    if (
        target.is_relative_to(out.resolve())
        or target.is_dir()
        or any(target == item or (item.is_dir() and target.is_relative_to(item)) for item in protected)
    ):
        raise ValueError("Report handoff must be separate from the input and result files")


def publish_handoff(path, out, legacy_status):
    validate_handoff(path, out)
    atomic_json(
        path,
        {
            "status": list(legacy_status.items()),
            "input_sha256": {name: file_sha256(out / name) for name in ("annotation.tsv", "abundance.tsv")},
        },
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--handoff", required=True, type=Path)
    parser.add_argument("--outdir", required=True, type=Path)
    parser.add_argument("--copies", type=json.loads, default={})
    parser.add_argument("--recompute", action="append", default=[], choices=sorted(RECOMPUTED_WRITERS))
    args = parser.parse_args()
    validate_handoff(
        args.handoff, args.outdir, [path for files in args.copies.values() for path in files.values()]
    )
    record = read_json(args.handoff)
    for name in ("annotation.tsv", "abundance.tsv"):
        if file_sha256(args.outdir / name) != record["input_sha256"][name]:
            raise ValueError(f"{name}: published view differs from the summary report handoff")
    status = dict(record["status"])
    abundance = read_legacy_tsv(args.outdir / "abundance.tsv")[1]
    ready = bool(status["catalog_sequences"]) and bool(abundance)
    annotation = read_legacy_tsv(args.outdir / "annotation.tsv")[1] if args.recompute else []
    write_reports(
        args.outdir,
        status,
        args.copies,
        ready=ready,
        recomputed=args.recompute,
        annotation=annotation,
        abundance=abundance,
    )


if __name__ == "__main__":
    main()
