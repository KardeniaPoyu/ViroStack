"""Record completed outputs for explicit cross-run reuse, including failed runs."""

import json
from pathlib import Path

from control.identity import IdentityError, atomic_json, file_hash, now


def record_products(ctx, finished_outputs):
    root = ctx.run / "results"
    target = ctx.run / "provenance/products.json"
    prior = json.loads(target.read_text()) if target.exists() else {}
    files = prior.get("files", {})
    directories = prior.get("directories", {})
    for raw in finished_outputs:
        path = Path(str(raw)).resolve()
        if root != path and root not in path.parents:
            continue
        candidates = path.rglob("*") if path.is_dir() else [path]
        members = []
        for item in candidates:
            if item.is_file() and item.name != ".snakemake_timestamp":
                relative = str(item.relative_to(ctx.run))
                files[relative] = {"sha256": file_hash(item), "size": item.stat().st_size}
                members.append(relative)
        if path.is_dir():
            directories[str(path.relative_to(ctx.run))] = sorted(members)
    atomic_json(
        target,
        {
            "schema_version": 1,
            "recorded": now(),
            "files": files,
            "directories": directories,
            "scope": "completed Snakemake rule outputs; not biological acceptance",
        },
    )


def verify_import(path):
    """An unowned external input needs no fabricated history; owned outputs do."""
    path = Path(path).resolve()
    for root in path.parents:
        if not (root / "provenance/run.json").is_file():
            continue
        if (root / ".writer").exists():
            raise IdentityError(f"Imported run has an active/unknown writer: {root}", code="IDN010")
        record = root / "provenance/products.json"
        if not record.is_file():
            raise IdentityError(f"No completed-product record for imported result: {path}", code="IDN010")
        contents = json.loads(record.read_text())
        files = contents.get("files", {})
        if not path.exists():
            raise IdentityError(f"Imported result is incomplete or missing: {path}", code="IDN010")
        entries = list(path.rglob("*")) if path.is_dir() else [path]
        if path.is_dir():
            declared = contents.get("directories", {}).get(str(path.relative_to(root)))
            actual = sorted(
                str(item.relative_to(root))
                for item in entries
                if item.is_file() and item.name != ".snakemake_timestamp"
            )
            if declared is None or actual != declared:
                raise IdentityError(
                    f"Imported directory membership changed or was not declared: {path}", code="IDN010"
                )
        for item in entries:
            if not item.is_file() or item.name == ".snakemake_timestamp":
                continue
            expected = files.get(str(item.relative_to(root)))
            if not expected or file_hash(item) != expected.get("sha256"):
                raise IdentityError(f"Imported result is incomplete or changed: {item}", code="IDN010")
        return {
            "run": str(root),
            "path": str(path),
            "run_identity": json.loads((root / "provenance/run.json").read_text())["identity"],
        }
    return None


def invalidate_products(ctx, pending_outputs):
    """A scheduled writer invalidates older receipts before it can touch output."""
    target = ctx.run / "provenance/products.json"
    if not target.exists():
        return
    record = json.loads(target.read_text())
    pending = [Path(str(raw)).resolve() for raw in pending_outputs]

    def overlaps(relative):
        path = (ctx.run / relative).resolve()
        return any(path == item or path in item.parents or item in path.parents for item in pending)

    record["files"] = {key: value for key, value in record.get("files", {}).items() if not overlaps(key)}
    record["directories"] = {
        key: value for key, value in record.get("directories", {}).items() if not overlaps(key)
    }
    atomic_json(target, record)
