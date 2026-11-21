"""Finish the four legacy reports using an already published annotation view."""

import argparse
import json
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "workflow/scripts"))
from catalogs.common import table  # noqa: E402
from compatibility_view import LAYOUT  # noqa: E402
from control.module_api import load_api  # noqa: E402
from lib.atomic_json import atomic_json  # noqa: E402
from lib.content_hash import file_sha256  # noqa: E402
from lib.contracts import read_json  # noqa: E402
from lib.tables import read_legacy_tsv  # noqa: E402


def write_reports(out, legacy_status, annotation, abundance, *, lifestyle, host):
    out.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".legacy-reports-", dir=out) as directory:
        stage = Path(directory)
        if lifestyle:
            owner = load_api(REPO, "legacy_lifestyle_report")
            owner.summarize_lifestyle(annotation, abundance, stage)
        if host:
            owner = load_api(REPO, "legacy_host_report")
            owner.summarize_host(annotation, abundance, stage)
        for name, columns in read_json(LAYOUT)["empty_tables"].items():
            if (name.startswith("lifestyle") and not lifestyle) or (name.startswith("host") and not host):
                table(stage / name, columns, [])
        receipt = stage / "status.json"
        receipt.write_text(json.dumps(legacy_status, indent=2) + "\n")
        for path in sorted(stage.iterdir()):
            if path != receipt:
                path.replace(out / path.name)
        receipt.replace(out / receipt.name)


def validate_handoff(path, out, inputs=()):
    target = path.resolve()
    protected = {Path(item).resolve() for item in inputs if item}
    if (
        target.is_relative_to(out.resolve())
        or target.is_dir()
        or any(target == item or (item.is_dir() and target.is_relative_to(item)) for item in protected)
    ):
        raise ValueError("Report handoff must be separate from the input and result files")


def publish_handoff(path, out, legacy_status, annotation=(), *, lifestyle=False, host=False):
    validate_handoff(path, out)
    atomic_json(
        path,
        {
            "status": list(legacy_status.items()),
            "annotation": annotation if lifestyle or host else [],
            "lifestyle": lifestyle,
            "host": host,
            "input_sha256": {name: file_sha256(out / name) for name in ("annotation.tsv", "abundance.tsv")},
        },
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--handoff", required=True, type=Path)
    parser.add_argument("--outdir", required=True, type=Path)
    args = parser.parse_args()
    validate_handoff(args.handoff, args.outdir)
    record = read_json(args.handoff)
    for name in ("annotation.tsv", "abundance.tsv"):
        if file_sha256(args.outdir / name) != record["input_sha256"][name]:
            raise ValueError(f"{name}: published view differs from the summary report handoff")
    abundance = (
        read_legacy_tsv(args.outdir / "abundance.tsv")[1] if record["lifestyle"] or record["host"] else []
    )
    write_reports(
        args.outdir,
        dict(record["status"]),
        record["annotation"],
        abundance,
        lifestyle=record["lifestyle"],
        host=record["host"],
    )


if __name__ == "__main__":
    main()
