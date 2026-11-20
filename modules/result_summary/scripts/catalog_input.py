"""Bind the representative sequence input and verify its typed catalog receipt."""

from __future__ import annotations

import sys
from dataclasses import dataclass, replace
from pathlib import Path
from typing import TYPE_CHECKING

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from control.product_bindings import BindingError, bundle_member_paths  # noqa: E402
from lib.content_hash import file_sha256  # noqa: E402
from lib.contracts import inside, read_fields, read_json, schema_registry  # noqa: E402

if TYPE_CHECKING:
    from control.config import Context

CATALOG_KIND = "votu_catalog@1"
SEQUENCE_ROLE = "sequence_file"


@dataclass(frozen=True)
class CatalogInput:
    sequence_file: str
    manifest: str | None = None

    @property
    def dependencies(self) -> tuple[str, ...]:
        return (self.sequence_file, self.manifest) if self.manifest else (self.sequence_file,)


def bind_catalog(ctx: Context, *, name: str | None = None) -> CatalogInput:
    """Resolve the selected product without reading native outputs during DAG planning."""
    if name is None and not ctx.products(CATALOG_KIND):
        return CatalogInput(ctx.catalog())

    product = ctx.product(CATALOG_KIND, name=name)
    schema = schema_registry(ctx.repo / "schemas")[CATALOG_KIND]
    try:
        files = bundle_member_paths(product, schema, ctx.data_path)
        if product.origin == "imported" and len(product.files) > 1:
            # A complete explicit binding must agree with the manifest, just like a
            # manifest-only import. Leave byte checks to the summary job.
            recorded = bundle_member_paths(
                replace(product, files={"manifest": files["manifest"]}),
                schema,
                ctx.data_path,
            )
            if files != recorded:
                raise ValueError(f"{product.name}: catalog files disagree with the selected manifest")
        return CatalogInput(files[SEQUENCE_ROLE], files["manifest"])
    except (OSError, KeyError, TypeError, ValueError) as exc:
        raise BindingError(str(exc), schema["binding_error_code"]) from exc


def verified_catalog(sequence_file: Path | str, *, manifest: Path | str | None = None) -> Path:
    """Check the selected sequence identity while retaining direct historical inputs."""
    sequence = Path(sequence_file)
    if manifest is None:
        return sequence

    manifest = Path(manifest).resolve()
    schema = schema_registry(ROOT / "schemas")[CATALOG_KIND]
    bundle = read_json(manifest)
    if not isinstance(bundle, dict) or set(bundle) != {"metadata", "files"}:
        raise ValueError(f"{manifest}: catalog bundle must contain metadata and files")
    files = bundle["files"]
    roles = schema["members"]
    if not isinstance(files, dict) or set(files) != set(roles):
        raise ValueError(f"{manifest}: catalog files do not match the required roles")
    members = {role: inside(manifest.parent, files[role]) for role in roles}
    if len(set(members.values())) != len(members) or manifest in members.values():
        raise ValueError(f"{manifest}: catalog file roles must use distinct files")
    recorded_sequence = members[SEQUENCE_ROLE]
    if sequence.resolve() != recorded_sequence:
        raise ValueError(f"{manifest}: planned catalog sequence file differs from the manifest")
    metadata = read_fields(bundle["metadata"], schema["fields"], manifest)
    digest_field = roles[SEQUENCE_ROLE]["digest_field"]
    if file_sha256(recorded_sequence) != metadata[digest_field]:
        raise ValueError(f"{manifest}: catalog sequence file does not match its declared SHA-256")
    return recorded_sequence
