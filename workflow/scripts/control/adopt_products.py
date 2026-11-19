"""Existing products handed to `init`: a vOTU catalog and, optionally, its abundance matrices.

Everything is validated before the project is written, so a mismatch leaves no half-made project.
"""

from __future__ import annotations

import gzip
from collections import Counter
from pathlib import Path
from typing import Any

from control.config import ConfigError, imported_membership_error

CODE = "CFG006"
MATRICES = ("counts", "tpm", "rpkm", "mean_depth")
ABUNDANCE_DIR_FILES = {
    "counts": "votu_counts_breadth_filtered.tsv",
    "tpm": "votu_tpm.tsv",
    "rpkm": "votu_rpkm.tsv",
    "mean_depth": "votu_mean_depth.tsv",
}
FLAGS = ("catalog", "abundance_dir", *MATRICES, "members", "clusters")


def _flag(name: str) -> str:
    return "--" + name.replace("_", "-")


def _fail(message: str) -> None:
    raise ConfigError(message, code=CODE)


def _existing(path: Any, flag: str) -> Path:
    resolved = Path(path).expanduser().resolve()
    if not resolved.is_file():
        _fail(f"{flag}: file not found: {resolved}")
    return resolved


def _some(ids) -> str:
    listed = sorted(ids)
    more = f" (and {len(listed) - 5} more)" if len(listed) > 5 else ""
    return ", ".join(listed[:5]) + more


def _repeated(ids: list[str]) -> set[str]:
    return {name for name, count in Counter(ids).items() if count > 1}


def catalog_ids(path: Path) -> list[str]:
    opener = gzip.open if path.suffix == ".gz" else open
    ids = []
    with opener(path, "rt") as handle:
        for line in handle:
            if line.startswith(">"):
                words = line[1:].split()
                ids.append(words[0] if words else "")
    if not ids or "" in ids:
        _fail(f"--catalog: {path} has no sequences or a sequence without an id")
    if _repeated(ids):
        _fail(f"--catalog: {path} repeats sequence ids: {_some(_repeated(ids))}")
    return ids


def _compare_ids(path: Path, found: list[str], expected: set[str], what: str) -> None:
    if _repeated(found):
        _fail(f"{path}: {what} repeated: {_some(_repeated(found))}")
    foreign = set(found) - expected
    if foreign:
        _fail(f"{path}: {len(foreign)} {what} not in the catalog: {_some(foreign)}")
    missing = expected - set(found)
    if missing:
        _fail(f"{path}: {len(missing)} catalog sequence ids have no row: {_some(missing)}")


def _read_matrix(path: Path) -> tuple[list[str], list[str]]:
    with open(path) as handle:
        header = handle.readline().rstrip("\r\n").split("\t")
        rows = [line.rstrip("\r\n").split("\t", 1)[0] for line in handle if line.strip()]
    if header[0] != "vOTU":
        _fail(f"{path}: first column must be named `vOTU`, found {header[0]!r}")
    samples = header[1:]
    if not samples or len(set(samples)) != len(samples) or "" in samples:
        _fail(f"{path}: needs one uniquely named column per sample after `vOTU`")
    return samples, rows


def check_recipe(recipe: dict[str, Any]) -> None:
    declared = [entry["name"] for entry in recipe.get("inputs") or []]
    if "viral_catalog" not in declared:
        _fail(
            "--catalog fits only a recipe that starts from inputs.viral_catalog; "
            f"{recipe['name']!r} does not (use catalog-to-virome-ecology)"
        )


def collect(args: Any) -> dict[str, Any] | None:
    """Validate the product flags of `init`; None when none was given."""
    given = {name: getattr(args, name, None) for name in FLAGS}
    if not any(given.values()):
        return None
    if not given["catalog"]:
        used = ", ".join(_flag(name) for name, value in given.items() if value)
        _fail(f"{used} needs --catalog: the matrices are checked against the catalog's sequence ids")
    catalog = _existing(given["catalog"], "--catalog")
    expected = set(catalog_ids(catalog))
    products: dict[str, Any] = {"catalog": catalog, "imports": {}, "samples": []}

    matrices = {name: given[name] for name in MATRICES if given[name]}
    if given["abundance_dir"]:
        if matrices:
            _fail("Use either --abundance-dir or the four matrix flags, not both")
        directory = Path(given["abundance_dir"]).expanduser().resolve()
        matrices = {name: directory / filename for name, filename in ABUNDANCE_DIR_FILES.items()}
        absent = [str(path) for path in matrices.values() if not path.is_file()]
        if absent:
            _fail("--abundance-dir: missing " + ", ".join(absent))
    if matrices and len(matrices) != len(MATRICES):
        absent = ", ".join(_flag(name) for name in MATRICES if name not in matrices)
        _fail(f"Abundance matrices are imported all four or none; missing {absent}")
    first: tuple[Path, list[str]] | None = None
    for name in MATRICES if matrices else ():
        path = _existing(matrices[name], _flag(name))
        samples, rows = _read_matrix(path)
        _compare_ids(path, rows, expected, "vOTU ids")
        if first is None:
            first = (path, samples)
        elif samples != first[1]:
            odd = set(samples) ^ set(first[1])
            detail = f"differing: {_some(odd)}" if odd else "same names, different order"
            _fail(f"{path}: sample columns differ from {first[0]} ({detail})")
        products["imports"][name] = path
    if first:
        products["samples"] = first[1]

    if bool(given["members"]) != bool(given["clusters"]):
        _fail("--members and --clusters are given together or not at all")
    if given["clusters"]:
        if not matrices:
            _fail("--members/--clusters are imported together with the four abundance matrices")
        members = _existing(given["members"], "--members")
        clusters = _existing(given["clusters"], "--clusters")
        with open(clusters) as handle:
            representatives = [line.rstrip("\r\n").split("\t")[0] for line in handle if line.strip()]
        _compare_ids(clusters, representatives, expected, "cluster representatives")
        # The catalog's own membership rules, the ones the summary applies (audit V54). An import layout
        # names its manifest's id column and checks it itself (control.layout_import), so it passes None.
        id_column = getattr(args, "members_id_column", "joint_id")
        message = imported_membership_error(members, clusters, id_column) if id_column else None
        if message:
            raise ConfigError(message, code="CFG021")
        products["imports"]["members"] = members
        products["imports"]["clusters"] = clusters
    return products


def apply(recipe: dict[str, Any], products: dict[str, Any]) -> dict[str, Any]:
    """Return a copy of the recipe data with the catalog and imports written in."""
    check_recipe(recipe)
    recipe = dict(recipe, input_values={"viral_catalog": str(products["catalog"])})
    imports = {name: str(path) for name, path in products["imports"].items()}
    if not imports:
        return recipe
    modules = []
    for entry in recipe["modules"]:
        entry = dict(entry)
        parameters = dict(entry.get("parameters") or {})
        if entry["name"] == "viral_abundance":
            entry["enabled"] = False
            entry["comment"] = (
                "Off: the abundance matrices were imported by `init` (see result_summary.imports).\n"
                "To map reads instead: enable this, fill read1/read2 in samples.tsv and remove the\n"
                "`abundance` and `imports` parameters below."
            )
        elif entry["name"] in ("viral_diversity", "amg_evidence"):
            parameters["abundance"] = imports["tpm"]
        elif entry["name"] == "result_summary":
            # Added to the recipe's own imports (its DRAM-v, CheckV ... tables stay); a key both name
            # takes the product given to `init`, as for every other value `init` writes (audit V36).
            parameters["imports"] = {**(parameters.get("imports") or {}), **imports}
        if parameters:
            entry["parameters"] = parameters
        modules.append(entry)
    return dict(recipe, modules=modules)
