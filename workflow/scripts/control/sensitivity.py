"""Sensitivity analysis: vary one setting, reuse what still applies, compare the headline results.

``pipeline.py sensitivity --config CONFIG --set MODULE.KEY=VALUE --run DIR`` writes a copy of the
configuration (next to it, so relative paths keep working) with one module parameter changed and a new
run directory, after checking that the setting exists and the value has the template's type. The
variant run reuses unaffected products of a finished run through ``extend --from-run`` (reuse refuses
whatever the change affects), and ``pipeline.py compare --run A --run B`` reports whether the headline
results hold: vOTU count, overlap of the most abundant vOTUs, rank correlation of mean TPM over shared
vOTUs, vOTUs retained per sample and mean Shannon diversity. vOTUs are matched by the SHA-256 of their
representative sequence when the catalogs record it, else by identifier. Nothing in either run changes.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

import yaml

from control.config import ConfigError, load_context, read_yaml, resolve

TOP = 10


def set_nested(mapping: dict, keys: list[str], value: object) -> None:
    for key in keys[:-1]:
        mapping = mapping.setdefault(key, {})
    mapping[keys[-1]] = value


def vary(config: Path, setting: str, value_text: str, run_dir: str, label: str, repo: Path) -> Path:
    """Write CONFIG.LABEL.yaml with ``setting`` changed and ``run.directory`` set; returns its path."""
    config = Path(config).resolve()
    module, _, key = setting.partition(".")
    if not key:
        raise ConfigError(f"--set needs MODULE.KEY=VALUE, got {setting!r}", code="SEN001")
    raw = read_yaml(config)
    entry = (raw.get("modules") or {}).get(module)
    if not entry or not entry.get("enabled"):
        raise ConfigError(f"Module {module} is not enabled in {config}", code="SEN001")
    parameters = dict(entry.get("parameters") or {})
    if entry.get("config"):
        parameters = read_yaml(resolve(entry["config"], config.parent)) or {}
    set_nested(parameters, key.split("."), yaml.safe_load(value_text))
    raw["modules"][module] = {"enabled": True, "parameters": parameters}
    raw.setdefault("run", {})["directory"] = run_dir
    output = config.with_name(f"{config.stem}.{label}.yaml")
    if output.exists():
        raise ConfigError(f"Refusing to overwrite {output}", code="SEN001")
    output.write_text(yaml.safe_dump(raw, sort_keys=False))
    try:
        load_context(output, repo)  # unknown keys and wrong types fail here, with their own code
    except ConfigError:
        output.unlink()
        raise
    return output


def read_tsv(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        return []
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def sequence_keys(run: Path) -> dict[str, str]:
    """vOTU id -> key: the representative's sequence SHA-256 where members.tsv records it."""
    return {
        row["joint_id"]: row["sequence_sha256"]
        for row in read_tsv(run / "results/viral_catalog/members.tsv")
        if row.get("sequence_sha256")
    }


def mean_tpm(run: Path) -> dict[str, float]:
    keys = sequence_keys(run)
    means = {}
    for row in read_tsv(run / "results/viral_abundance/votu_tpm.tsv"):
        values = [float(value or 0) for name, value in row.items() if name != "vOTU"]
        means[keys.get(row["vOTU"], row["vOTU"])] = sum(values) / len(values) if values else 0.0
    return means


def ranks(values: list[float]) -> list[float]:
    order = sorted(range(len(values)), key=lambda index: values[index])
    result = [0.0] * len(values)
    position = 0
    while position < len(order):
        end = position
        while end + 1 < len(order) and values[order[end + 1]] == values[order[position]]:
            end += 1
        for index in order[position : end + 1]:
            result[index] = (position + end) / 2 + 1
        position = end + 1
    return result


def spearman(a: list[float], b: list[float]) -> float | None:
    if len(a) < 3:
        return None
    ra, rb = ranks(a), ranks(b)
    mean_a, mean_b = sum(ra) / len(ra), sum(rb) / len(rb)
    cov = sum((x - mean_a) * (y - mean_b) for x, y in zip(ra, rb))
    var = (sum((x - mean_a) ** 2 for x in ra) * sum((y - mean_b) ** 2 for y in rb)) ** 0.5
    return round(cov / var, 4) if var else None


def headline(run: Path) -> dict:
    tpm = mean_tpm(run)
    alpha = [
        float(row["shannon"])
        for row in read_tsv(run / "results/viral_diversity/alpha.tsv")
        if row.get("shannon")
    ]
    retained = {
        row["sample_id"]: int(row["retained_votu"])
        for row in read_tsv(run / "results/viral_abundance/sample_mapping_summary.tsv")
    }
    return {
        "votus": len(tpm),
        "top": sorted(tpm, key=lambda key: -tpm[key])[:TOP],
        "retained_votu_by_sample": retained,
        "mean_shannon": round(sum(alpha) / len(alpha), 4) if alpha else None,
        "tpm": tpm,
    }


def compare_runs(run_a: Path, run_b: Path) -> dict:
    a, b = headline(Path(run_a)), headline(Path(run_b))
    shared = sorted(set(a["tpm"]) & set(b["tpm"]))
    top_a, top_b = set(a["top"]), set(b["top"])
    return {
        "runs": [str(run_a), str(run_b)],
        "votus": [a["votus"], b["votus"]],
        "shared_votus": len(shared),
        "top_overlap_jaccard": round(len(top_a & top_b) / len(top_a | top_b), 4) if top_a | top_b else None,
        "mean_tpm_spearman_shared": spearman([a["tpm"][k] for k in shared], [b["tpm"][k] for k in shared]),
        "retained_votu_by_sample": [a["retained_votu_by_sample"], b["retained_votu_by_sample"]],
        "mean_shannon": [a["mean_shannon"], b["mean_shannon"]],
    }


def write_comparison(run_a: Path, run_b: Path, out: Path) -> list[Path]:
    data = compare_runs(run_a, run_b)
    out.mkdir(parents=True, exist_ok=True)
    report, text = out / "compare.json", out / "compare.md"
    report.write_text(json.dumps(data, indent=2) + "\n")
    lines = [
        "# Run comparison",
        "",
        f"A: `{data['runs'][0]}`  ",
        f"B: `{data['runs'][1]}`",
        "",
        "| Measure | Value |",
        "|---|---|",
        f"| vOTUs (A, B) | {data['votus'][0]}, {data['votus'][1]} |",
        f"| vOTUs in both | {data['shared_votus']} |",
        f"| Overlap of the {TOP} most abundant (Jaccard) | {data['top_overlap_jaccard']} |",
        f"| Spearman of mean TPM over shared vOTUs | {data['mean_tpm_spearman_shared']} |",
        f"| Mean Shannon (A, B) | {data['mean_shannon'][0]}, {data['mean_shannon'][1]} |",
        "",
        "Retained vOTUs per sample are in compare.json. Whether a difference matters is a judgement for the",
        "authors; this table only says what changed.",
        "",
    ]
    text.write_text("\n".join(lines))
    return [report, text]
