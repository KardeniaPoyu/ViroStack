"""Sensitivity analysis: vary one setting, reuse what still applies, compare the headline results.

``pipeline.py sensitivity --config CONFIG --set MODULE.KEY=VALUE --run DIR`` writes a copy of the
configuration (next to it, so relative paths keep working) with one module parameter changed and a new
run directory, after checking that the setting exists and the value has the template's type. The
variant run reuses unaffected products of a finished run through ``extend --from-run`` (reuse refuses
whatever the change affects), and ``pipeline.py compare --run A --run B`` reports whether the headline
results hold: vOTU count, overlap of the most abundant vOTUs, rank correlation of mean TPM over shared
vOTUs, vOTUs retained per sample and mean Shannon diversity. Nothing in either run changes.

vOTUs are matched by the SHA-256 of their upper-case representative sequence (as ``members.tsv``
records it), read from the FASTA whose records are the rows of the run's matrices: its own
``results/viral_catalog/representatives.fna`` when viral_catalog ran, else the imported
``inputs.viral_catalog`` of its recorded configuration, which must still have the content the run's
identity recorded (audit V55). A matrix row without a representative sequence, or two representatives
with one sequence, is refused (SEN005): names never match vOTUs across catalogs.

Each run's TPM matrix and retained vOTUs come from that run's own default abundance policy, as its
recorded configuration names it (``control.config.recorded_abundance``), read from that policy's own
folder: CoverM ``primary`` under ``coverm_primary/`` for runs of the current default, breadth_filtered
under ``breadth_filtered/`` (at the unprefixed names in runs of releases before B4-D5). A run whose
configuration names no default policy is read as breadth_filtered, its default at the time (B4-D5).
``abundance_policy`` in compare.json says which; a run without a recorded configuration or without
viral_abundance is refused (SEN003). Mean Shannon comes from ``viral_diversity/alpha.tsv``, which may
have been computed from another policy's matrix (``viral_diversity.policy``): ``diversity`` in
compare.json names each table, the matrix it was computed from and that matrix's policy, as the
table's own ``status.json`` records them (audit V35).

A table compare reads that is missing is an error (SEN004), never an empty result; a header-only matrix
is a catalog of zero vOTUs over the samples its header names (audit V43). A value written ``NA`` (or
left blank) is missing, never zero: a sample with zero total abundance has ``NA`` Shannon in
``alpha.tsv`` and is left out of the mean. Each statistic reports how many samples it used
(``samples`` in compare.json). Statistics use all samples of each run; ``sample_sets`` says which
samples the runs share. An undefined statistic is ``null`` (``NA`` in compare.md) with its reason in
``not_computed`` (decision B5-D6): no shared sample, two empty top sets, fewer than three shared vOTUs,
or ranks without variance.
"""

from __future__ import annotations

import csv
import hashlib
import json
import math
from pathlib import Path

import yaml

from control.config import BREADTH_POLICY, ConfigError, load_context, read_yaml, recorded_abundance, resolve
from control.identity import file_hash
from control.status import latest_effective_config, read_json
from lib.fasta import read_fasta

TOP = 10
MISSING = {"", "NA"}
# vOTUs kept per sample in each policy's sample_mapping_summary.tsv (abundance/breadth_filtered.py,
# abundance/aggregate_coverm.py).
RETAINED_COLUMN = {
    BREADTH_POLICY: "retained_votu",
    "primary": "breadth_retained_votu",
    "strict": "breadth_retained_votu",
}
STATISTICS_USE = (
    "all samples of each run, not only the shared ones: mean TPM over every sample column of its matrix, "
    "mean Shannon over every sample with a value; the vOTU statistics need at least one shared sample"
)
VOTU_IDENTITY = "SHA-256 of the upper-case representative sequence"
REPRESENTATIVES = "results/viral_catalog/representatives.fna"


def value(text: str | None, where: str) -> float | None:
    """A table cell as a number; ``NA`` or blank is missing (None); anything else must be finite."""
    text = (text or "").strip()
    if text in MISSING:
        return None
    try:
        number = float(text)
    except ValueError:
        raise ConfigError(f"{where}: not a number: {text!r}", code="SEN002") from None
    if not math.isfinite(number):
        raise ConfigError(f"{where}: not a finite number: {text!r}", code="SEN002")
    return number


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


def relative(path: Path | str, run: Path) -> str:
    """A path inside the run as run-relative text; a path outside it (an import) as it is."""
    path = Path(path)
    for root in (run, run.resolve()):
        try:
            return str(path.relative_to(root))
        except ValueError:
            continue
    return str(path)


def read_table(path: Path, run: Path, what: str) -> tuple[list[str], list[dict[str, str]]]:
    """Header and rows of a table compare reads; a missing file is SEN004, never an empty table."""
    if not path.is_file():
        raise ConfigError(f"{run}: {what} is missing: {path}", code="SEN004")
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        rows = list(reader)
    if not reader.fieldnames:
        raise ConfigError(f"{path}: the table has no header line", code="SEN002")
    return list(reader.fieldnames), rows


def module_enabled(effective: dict, name: str) -> bool:
    return bool(((effective.get("modules") or {}).get(name) or {}).get("enabled"))


def catalog_fasta(run: Path, effective: dict) -> Path:
    """The FASTA whose records are the rows of the run's abundance matrices.

    The run's own representatives when viral_catalog ran; else ``inputs.viral_catalog`` of its recorded
    configuration, with the content the run's identity recorded for it (when it recorded one)."""
    if module_enabled(effective, "viral_catalog"):
        path = run / REPRESENTATIVES
        if not path.is_file():
            raise ConfigError(
                f"{run}: the catalog's representative sequences are missing: {path}", code="SEN004"
            )
        return path
    imported = (effective.get("inputs") or {}).get("viral_catalog")
    if not imported:
        raise ConfigError(
            f"{run}: the recorded configuration names no catalog (viral_catalog is off and "
            "inputs.viral_catalog is not set), so its vOTUs have no representative sequences",
            code="SEN005",
        )
    path = Path(imported)
    if not path.is_file():
        raise ConfigError(
            f"{run}: the imported catalog (inputs.viral_catalog) is missing: {path}", code="SEN004"
        )
    identity = (read_json(run / "provenance/run.json") or {}).get("scientific_identity") or {}
    recorded = (identity.get("input_roles") or {}).get("viral_catalog")
    if isinstance(recorded, dict) and recorded.get("content_identity"):
        if file_hash(path) != recorded["content_identity"]:
            raise ConfigError(
                f"{run}: the imported catalog {path} changed since the run read it (its content differs "
                "from the identity the run recorded)",
                code="SEN005",
            )
    return path


def sequence_keys(run: Path, effective: dict) -> tuple[str, dict[str, str]]:
    """(catalog as reported, vOTU id -> SHA-256 of its upper-case representative sequence)."""
    path = catalog_fasta(run, effective)
    keys: dict[str, str] = {}
    owners: dict[str, str] = {}
    for identifier, sequence in read_fasta(path):
        digest = hashlib.sha256(sequence.upper().encode()).hexdigest()
        if identifier in keys:
            raise ConfigError(f"{path}: representative {identifier} is listed twice", code="SEN005")
        if digest in owners:
            raise ConfigError(
                f"{path}: representatives {owners[digest]} and {identifier} have the same sequence; vOTUs "
                "are matched by sequence, so these two cannot be told apart",
                code="SEN005",
            )
        owners[digest] = identifier
        keys[identifier] = digest
    return relative(path, run), keys


def abundance(run: Path, metric: str, effective: dict | None) -> tuple[str, Path]:
    """(policy, path) of the run's own default-policy matrix for ``metric``; SEN003 when it cannot be named."""
    try:
        return recorded_abundance(effective, run, metric)
    except ValueError as exc:
        raise ConfigError(f"{run}: {exc}", code="SEN003") from None


def mean_tpm(run: Path, path: Path, keys: dict[str, str], catalog: str) -> tuple[dict[str, float], list[str]]:
    """Mean TPM per vOTU key over the samples with a value, and the sample columns of the header."""
    header, rows = read_table(path, run, "the default-policy TPM matrix")
    if header[0] != "vOTU":
        raise ConfigError(f"{path}: the first column is {header[0]!r}, not vOTU", code="SEN002")
    samples = header[1:]
    means = {}
    for row in rows:
        votu = row["vOTU"]
        if votu not in keys:
            raise ConfigError(
                f"{path}: vOTU {votu} has no representative sequence in {catalog}", code="SEN005"
            )
        cells = [value(row[name], f"{path} {votu} {name}") for name in samples]
        present = [cell for cell in cells if cell is not None]
        means[keys[votu]] = sum(present) / len(present) if present else 0.0
    return means, samples


def diversity(run: Path, effective: dict) -> dict:
    """Mean Shannon of the run's alpha.tsv, and the matrix and policy its own status.json records."""
    if not module_enabled(effective, "viral_diversity"):
        return {
            "table": None,
            "abundance": None,
            "policy": None,
            "mean_shannon": None,
            "mean_shannon_reason": "viral_diversity_not_enabled",
            "samples": 0,
            "not_available": 0,
        }
    folder = run / "results/viral_diversity"
    status = folder / "status.json"
    if not status.is_file():
        raise ConfigError(f"{run}: viral_diversity's status.json is missing: {status}", code="SEN004")
    record = json.loads(status.read_text())
    alpha_path = folder / "alpha.tsv"
    _, rows = read_table(alpha_path, run, "viral_diversity's alpha.tsv")
    shannon = [value(row.get("shannon"), f"{alpha_path} {row.get('sample')}") for row in rows]
    alpha = [item for item in shannon if item is not None]
    source = record.get("abundance")
    return {
        "table": relative(alpha_path, run),
        "abundance": relative(source, run) if source else None,
        "policy": record.get("policy"),
        "mean_shannon": round(sum(alpha) / len(alpha), 4) if alpha else None,
        "mean_shannon_reason": None if alpha else "no_sample_with_shannon",
        "samples": len(alpha),
        "not_available": len(shannon) - len(alpha),
    }


def headline(run: Path) -> dict:
    effective = latest_effective_config(run)
    policy, tpm_path = abundance(run, "tpm", effective)
    _, summary_path = abundance(run, "summary", effective)
    catalog, keys = sequence_keys(run, effective)
    tpm, samples = mean_tpm(run, tpm_path, keys, catalog)
    _, summary = read_table(summary_path, run, "the default-policy sample_mapping_summary.tsv")
    retained = {row["sample_id"]: int(row[RETAINED_COLUMN[policy]]) for row in summary}
    shannon = diversity(run, effective)
    return {
        "abundance_policy": policy,
        "catalog": catalog,
        "votus": len(tpm),
        "top": sorted(tpm, key=lambda key: -tpm[key])[:TOP],
        "retained_votu_by_sample": retained,
        "diversity": shannon,
        "tpm": tpm,
        "sample_ids": samples,
        "samples": {
            "mean_tpm": len(samples),
            "mean_shannon": shannon["samples"],
            "shannon_not_available": shannon["not_available"],
            "retained_votu": len(retained),
        },
    }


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


def rank_correlation(a: list[float], b: list[float]) -> tuple[float | None, str | None]:
    """(Spearman correlation, None), or (None, reason) when it is undefined (decision B5-D6)."""
    if len(a) < 3:
        return None, "fewer_than_3_shared_votus"
    ra, rb = ranks(a), ranks(b)
    mean_a, mean_b = sum(ra) / len(ra), sum(rb) / len(rb)
    cov = sum((x - mean_a) * (y - mean_b) for x, y in zip(ra, rb))
    var = (sum((x - mean_a) ** 2 for x in ra) * sum((y - mean_b) ** 2 for y in rb)) ** 0.5
    return (round(cov / var, 4), None) if var else (None, "no_rank_variance")


def spearman(a: list[float], b: list[float]) -> float | None:
    return rank_correlation(a, b)[0]


def compare_runs(run_a: Path, run_b: Path) -> dict:
    a, b = headline(Path(run_a)), headline(Path(run_b))
    shared = sorted(set(a["tpm"]) & set(b["tpm"]))
    top_a, top_b = set(a["top"]), set(b["top"])
    in_both = sorted(set(a["sample_ids"]) & set(b["sample_ids"]))
    not_computed = {}
    if not in_both:
        jaccard = rho = None
        not_computed = {
            "top_overlap_jaccard": "no_shared_samples",
            "mean_tpm_spearman_shared": "no_shared_samples",
        }
    else:
        jaccard = round(len(top_a & top_b) / len(top_a | top_b), 4) if top_a | top_b else None
        if jaccard is None:
            not_computed["top_overlap_jaccard"] = "both_sets_empty"
        rho, reason = rank_correlation([a["tpm"][k] for k in shared], [b["tpm"][k] for k in shared])
        if reason:
            not_computed["mean_tpm_spearman_shared"] = reason
    describe = ("table", "abundance", "policy", "mean_shannon_reason")
    return {
        "runs": [str(run_a), str(run_b)],
        "abundance_policy": [a["abundance_policy"], b["abundance_policy"]],
        "catalog": [a["catalog"], b["catalog"]],
        "votu_identity": VOTU_IDENTITY,
        "votus": [a["votus"], b["votus"]],
        "shared_votus": len(shared),
        "top_overlap_jaccard": jaccard,
        "mean_tpm_spearman_shared": rho,
        # Statistic -> reason it is null (decision B5-D6); empty when every statistic is a number.
        "not_computed": not_computed,
        "retained_votu_by_sample": [a["retained_votu_by_sample"], b["retained_votu_by_sample"]],
        "mean_shannon": [a["diversity"]["mean_shannon"], b["diversity"]["mean_shannon"]],
        # Each run's diversity table, the matrix it was computed from and that matrix's policy (audit V35).
        "diversity": [{key: side["diversity"][key] for key in describe} for side in (a, b)],
        "sample_sets": {
            "a": len(a["sample_ids"]),
            "b": len(b["sample_ids"]),
            "shared": len(in_both),
            "only_in_a": sorted(set(a["sample_ids"]) - set(b["sample_ids"])),
            "only_in_b": sorted(set(b["sample_ids"]) - set(a["sample_ids"])),
            "statistics_use": STATISTICS_USE,
        },
        # Samples behind each statistic: (A, B). Shannon NA (zero total abundance) is not averaged.
        "samples": {key: [a["samples"][key], b["samples"][key]] for key in a["samples"]},
    }


def shown(number: float | None, reason: str | None) -> str:
    return f"NA ({reason})" if number is None else str(number)


def diversity_line(entry: dict) -> str:
    if entry["table"] is None:
        return f"none ({entry['mean_shannon_reason']})"
    return f"`{entry['table']}` from `{entry['abundance']}`, policy {entry['policy'] or 'not recorded'}"


def listed(names: list[str]) -> str:
    return ", ".join(names) if names else "none"


def write_comparison(run_a: Path, run_b: Path, out: Path) -> list[Path]:
    data = compare_runs(run_a, run_b)
    out.mkdir(parents=True, exist_ok=True)
    report, text = out / "compare.json", out / "compare.md"
    report.write_text(json.dumps(data, indent=2) + "\n")
    missing = data["not_computed"]
    shannon = [shown(data["mean_shannon"][i], data["diversity"][i]["mean_shannon_reason"]) for i in (0, 1)]
    sets = data["sample_sets"]
    lines = [
        "# Run comparison",
        "",
        f"A: `{data['runs'][0]}`  ",
        f"B: `{data['runs'][1]}`",
        "",
        "| Measure | Value |",
        "|---|---|",
        f"| Abundance policy read (A, B) | {data['abundance_policy'][0]}, {data['abundance_policy'][1]} |",
        f"| Catalog sequences (A, B) | `{data['catalog'][0]}`, `{data['catalog'][1]}` |",
        f"| vOTUs (A, B) | {data['votus'][0]}, {data['votus'][1]} |",
        f"| vOTUs in both (same representative sequence) | {data['shared_votus']} |",
        f"| Overlap of the {TOP} most abundant (Jaccard) | "
        f"{shown(data['top_overlap_jaccard'], missing.get('top_overlap_jaccard'))} |",
        "| Spearman of mean TPM over shared vOTUs | "
        f"{shown(data['mean_tpm_spearman_shared'], missing.get('mean_tpm_spearman_shared'))} |",
        f"| Mean Shannon (A, B) | {shannon[0]}, {shannon[1]} |",
        f"| Diversity table (A) | {diversity_line(data['diversity'][0])} |",
        f"| Diversity table (B) | {diversity_line(data['diversity'][1])} |",
        "",
        "| Samples | |",
        "|---|---|",
        f"| Samples (A, B) | {sets['a']}, {sets['b']} |",
        f"| Samples in both runs | {sets['shared']} |",
        f"| Only in A | {listed(sets['only_in_a'])} |",
        f"| Only in B | {listed(sets['only_in_b'])} |",
        f"| Statistics use | {sets['statistics_use']} |",
        "",
        "| Samples used (A, B) | |",
        "|---|---|",
        f"| Mean TPM (sample columns) | {data['samples']['mean_tpm'][0]}, {data['samples']['mean_tpm'][1]} |",
        f"| Mean Shannon | {data['samples']['mean_shannon'][0]}, {data['samples']['mean_shannon'][1]} |",
        "| Shannon NA (zero total, left out) | "
        f"{data['samples']['shannon_not_available'][0]}, {data['samples']['shannon_not_available'][1]} |",
        f"| Retained vOTUs | {data['samples']['retained_votu'][0]}, {data['samples']['retained_votu'][1]} |",
        "",
        "Retained vOTUs per sample are in compare.json. A value NA is undefined, with its reason in brackets",
        "(compare.json `not_computed`). Whether a difference matters is a judgement for the authors; this",
        "table only says what changed.",
        "",
    ]
    text.write_text("\n".join(lines))
    return [report, text]
