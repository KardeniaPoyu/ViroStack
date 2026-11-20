"""Source-derived independent virome table functions."""

import csv, math
from collections import Counter, defaultdict
from pathlib import Path

UNCLASSIFIED = {"", "unclassified", "na", "n/a", "-"}
RANKS = ("family", "genus")


def read_tsv(path: Path):
    if not path.is_file():
        raise ValueError(f"missing input: {path}")
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def parse_number(value, label: str, *, allow_blank=True):
    if value is None or str(value).strip() in {"", "NA", "N/A", "-"}:
        if allow_blank:
            return None
        raise ValueError(f"missing numeric value in {label}")
    try:
        parsed = float(str(value).strip())
    except ValueError as exc:
        raise ValueError(f"invalid numeric value {value!r} in {label}") from exc
    if not math.isfinite(parsed) or parsed < 0:
        raise ValueError(f"invalid non-negative finite value {value!r} in {label}")
    return parsed


def write_tsv(path: Path, rows, fields):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def annotation_index(rows):
    result = {}
    for row in rows:
        votu = (row.get("votu") or "").strip()
        if not votu:
            raise ValueError("annotation row lacks votu")
        if votu in result:
            raise ValueError(f"duplicate annotation votu: {votu}")
        result[votu] = row
    return result


def abundance_index(rows, known_votus):
    result = {}
    for row in rows:
        sample_id = (row.get("sample_id") or row.get("sample") or "").strip()
        votu = (row.get("votu") or "").strip()
        if not sample_id or not votu:
            raise ValueError("abundance row requires sample_id and votu")
        if votu not in known_votus:
            raise ValueError(f"abundance has vOTU absent from annotation: {votu}")
        key = (sample_id, votu)
        if key in result:
            raise ValueError(f"duplicate abundance row: {sample_id}/{votu}")
        result[key] = parse_number(row.get("tpm"), f"TPM {sample_id}/{votu}", allow_blank=False)
    return result


def classify_taxonomy(row, rank):
    from control.module_hooks import load_hooks

    owner = load_hooks(Path(__file__).resolve().parents[3] / "modules/taxonomy_composition/scripts/build.py")
    return owner.classify_taxonomy(row, rank)


def build_taxonomy(annotation, abundance, outdir):
    from control.module_hooks import load_hooks

    owner = load_hooks(Path(__file__).resolve().parents[3] / "modules/taxonomy_composition/scripts/build.py")
    return owner.build_taxonomy(annotation, abundance, outdir)


def novelty_label(row, identity_threshold, coverage_threshold):
    from control.module_hooks import load_hooks

    owner = load_hooks(Path(__file__).resolve().parents[3] / "modules/reference_novelty/scripts/build.py")
    return owner.novelty_label(row, identity_threshold, coverage_threshold)


def build_novelty(annotation, abundance, outdir, identity_threshold, coverage_threshold):
    from control.module_hooks import load_hooks

    owner = load_hooks(Path(__file__).resolve().parents[3] / "modules/reference_novelty/scripts/build.py")
    return owner.build_novelty(annotation, abundance, outdir, identity_threshold, coverage_threshold)


def dram_index(rows):
    result = defaultdict(list)
    for row in rows:
        scaffold = (row.get("scaffold") or "").strip()
        position = (row.get("gene_position") or "").strip()
        if not scaffold or not position:
            continue
        numeric = parse_number(position, f"gene_position {scaffold}", allow_blank=False)
        if int(numeric) != numeric:
            raise ValueError(f"non-integral gene_position {position!r} in {scaffold}")
        copied = dict(row)
        copied["_position"] = int(numeric)
        result[scaffold].append(copied)
    for records in result.values():
        records.sort(key=lambda row: row["_position"])
    return result


def compact_gene(row):
    return "|".join(
        [
            str(row.get("gene_position", "")),
            str(row.get("rank", "")),
            str(row.get("ko_id", "")),
            str(row.get("pfam_hits", "")),
            str(row.get("amg_flags", "")),
            str(row.get("is_transposon", "")),
        ]
    )


def build_amg_context(amg_rows, dram_rows, abundance, outdir, window):
    from control.module_hooks import load_hooks

    owner = load_hooks(Path(__file__).resolve().parents[3] / "modules/amg_summary/scripts/amg_context.py")
    return owner.build_amg_context(amg_rows, dram_rows, abundance, outdir, window)
