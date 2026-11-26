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
``abundance_policy`` in compare.json says which. A run made by ``extend --from-run`` that reused
viral_abundance reads the source run's matrices of that run's default policy, the ones its consumers
were bound to (``control.config.abundance_producer``); ``abundance_reused_from`` names that source run
(null for a run's own set). A run without a recorded configuration, or with viral_abundance neither
enabled nor reused, is refused (SEN003). Mean Shannon comes from ``viral_diversity/alpha.tsv``, which may
have been computed from another policy's matrix (``viral_diversity.policy``): ``diversity`` in
compare.json names each table, the matrix it was computed from and that matrix's policy, as the
table's own ``status.json`` records them (audit V35).

A table compare reads that is missing is an error (SEN004), never an empty result; a header-only matrix
is valid only for a catalog with zero vOTUs (audits V43 and V62). Native result files must
match the run's receipts when present (audit V66); legacy runs without receipts are marked unverified. A value written ``NA`` (or
left blank) is missing, never zero: a sample with zero total abundance has ``NA`` Shannon in
``alpha.tsv`` and is left out of the mean. Each statistic reports how many samples it used
(``samples`` in compare.json). Statistics use all samples of each run by default. ``--samples shared``
uses only samples present in both TPM matrices. ``sample_sets`` identifies the scope and overlap.
An undefined statistic is ``null`` (``NA`` in compare.md) with its reason in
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

from control.config import (
    BREADTH_POLICY,
    ConfigError,
    abundance_producer,
    load_context,
    read_yaml,
    recorded_abundance,
    resolve,
)
from control.identity import IdentityError, file_hash
from control.owner_declarations import ordered_owner_data
from control.products import verify_import
from control.status import effective_config, inspect_guard, list_attempts, read_json
from lib.fasta import read_fasta
from lib.feature_products import stable_path
from lib.legacy_routing import route_for_method

REPO = Path(__file__).resolve().parents[3]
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
SHARED_STATISTICS_USE = "only sample IDs present in both default-policy TPM matrices"
VOTU_IDENTITY = "SHA-256 of the upper-case representative sequence"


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


def has_product_receipts(run: Path) -> bool:
    return (run / "provenance/products.json").exists()


def verify_native_result(path: Path, run: Path) -> None:
    if not has_product_receipts(run):
        return
    receipt = verify_import(path)
    if not receipt or Path(receipt["run"]) != run.resolve() or Path(receipt["path"]) != path.absolute():
        raise IdentityError(f"{run}: no matching native product record for {path}", code="IDN010")


def read_table(path: Path, run: Path, what: str) -> tuple[list[str], list[dict[str, str]]]:
    """Header and rows of a table compare reads; a missing file is SEN004, never an empty table."""
    if not path.is_file():
        raise ConfigError(f"{run}: {what} is missing: {path}", code="SEN004")
    verify_native_result(path, run)
    with path.open(newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader, [])
        if not header:
            raise ConfigError(f"{path}: the table has no header line", code="SEN002")
        check_identifiers(path, header, "column names")
        rows = []
        for cells in reader:
            if not cells:  # Ignore blank lines as DictReader did.
                continue
            if len(cells) != len(header):
                raise ConfigError(
                    f"{path}: line {reader.line_num} has {len(cells)} fields, expected {len(header)}",
                    code="SEN002",
                )
            rows.append(dict(zip(header, cells)))
    return header, rows


def check_identifiers(path: Path, names: list[str], what: str) -> set[str]:
    seen = set()
    for name in names:
        if not name.strip():
            raise ConfigError(f"{path}: blank identifier in {what}", code="SEN002")
        if name in seen:
            raise ConfigError(f"{path}: repeated identifier {name!r} in {what}", code="SEN002")
        seen.add(name)
    return seen


def module_enabled(effective: dict, name: str) -> bool:
    return bool(((effective.get("modules") or {}).get(name) or {}).get("enabled"))


def catalog_fasta(run: Path, effective: dict, *, release: Path = REPO) -> Path:
    """The FASTA whose records are the rows of the run's abundance matrices.

    The run's own representatives when viral_catalog ran; else ``inputs.viral_catalog`` of its recorded
    configuration, with the content the run's identity recorded for it (when it recorded one)."""
    route = route_for_method("catalog", release)
    name = route["name"]
    if module_enabled(effective, name):
        path = run / stable_path(route["relative_file"], relative=True)
        if not path.is_file():
            raise ConfigError(
                f"{run}: the catalog's representative sequences are missing: {path}", code="SEN004"
            )
        verify_native_result(path, run)
        return path
    imported = (effective.get("inputs") or {}).get(name)
    if not imported:
        raise ConfigError(
            f"{run}: the recorded configuration names no catalog ({name} is off and "
            f"inputs.{name} is not set), so its vOTUs have no representative sequences",
            code="SEN005",
        )
    path = Path(imported)
    if not path.is_file():
        raise ConfigError(f"{run}: the imported catalog (inputs.{name}) is missing: {path}", code="SEN004")
    identity = (read_json(run / "provenance/run.json") or {}).get("scientific_identity") or {}
    recorded = (identity.get("input_roles") or {}).get(name)
    if isinstance(recorded, dict) and recorded.get("content_identity"):
        if file_hash(path) != recorded["content_identity"]:
            raise ConfigError(
                f"{run}: the imported catalog {path} changed since the run read it (its content differs "
                "from the identity the run recorded)",
                code="SEN005",
            )
    return path


def sequence_keys(run: Path, effective: dict, *, release: Path = REPO) -> tuple[str, dict[str, str]]:
    """(catalog as reported, vOTU id -> SHA-256 of its upper-case representative sequence)."""
    path = catalog_fasta(run, effective, release=release)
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


def producer_of(run: Path, effective: dict | None):
    """The run whose viral_abundance computed the matrices (itself, or a reused source run); SEN003."""
    try:
        return abundance_producer(effective, run)
    except ValueError as exc:
        raise ConfigError(f"{run}: {exc}", code="SEN003") from None


def producer_release(producer, release):
    """The release that wrote the producer's matrices: the run's own, or the reused source attempt's."""
    if not producer.reused:
        return release
    attempt = str(producer.record.get("source_attempt"))
    for entry in list_attempts(producer.run, inspect_guard(producer.run)):
        if str(entry.get("attempt")) == attempt and entry.get("release"):
            return Path(entry["release"])
    return None


def abundance(run: Path, metric: str, effective: dict | None, *, release=None) -> tuple[str, Path]:
    """(policy, path) of the run's default-policy matrix for ``metric``; SEN003 when it cannot be named."""
    producer = producer_of(run, effective)
    try:
        return recorded_abundance(
            producer.effective, producer.run, metric, release=producer_release(producer, release)
        )
    except ValueError as exc:
        raise ConfigError(f"{run}: {exc}", code="SEN003") from None


def tpm_samples(header: list[str], path: Path) -> list[str]:
    check_identifiers(path, header, "column names")
    if not header or header[0] != "vOTU":
        raise ConfigError(f"{path}: expected vOTU in the first column", code="SEN002")
    if len(header) < 2:
        raise ConfigError(f"{path}: the TPM matrix needs at least one sample column", code="SEN002")
    return header[1:]


def comparison_run_config(run):
    attempts = list_attempts(run, inspect_guard(run))
    latest = attempts[-1] if attempts else None
    recorded_release = (latest or {}).get("release")
    return effective_config(run, latest), Path(recorded_release) if recorded_release else None


def comparison_sample_ids(run: Path) -> set[str]:
    effective, release = comparison_run_config(run)
    _, path = abundance(run, "tpm", effective, release=release)
    if not path.is_file():
        raise ConfigError(f"{run}: the default-policy TPM matrix is missing: {path}", code="SEN004")
    with path.open(newline="") as handle:
        return set(tpm_samples(next(csv.reader(handle, delimiter="\t"), []), path))


def mean_tpm(
    run: Path, path: Path, keys: dict[str, str], catalog: str, cohort: set[str] | None = None
) -> tuple[dict[str, float | None], list[str]]:
    """Mean TPM per vOTU key over the samples with a value, and the sample columns of the header."""
    header, rows = read_table(path, run, "the default-policy TPM matrix")
    samples = tpm_samples(header, path)
    if cohort is not None and not cohort <= set(samples):
        raise ConfigError(f"{path}: sample axis changed during comparison", code="SEN002")
    selected = set(samples) if cohort is None else cohort
    observed = check_identifiers(path, [row["vOTU"] for row in rows], "vOTU rows")
    missing = sorted(keys.keys() - observed)
    if missing:
        raise ConfigError(
            f"{path}: {len(missing)} representative(s) in {catalog} have no TPM row: "
            f"{', '.join(missing[:5])}",
            code="SEN005",
        )
    means = {}
    for row in rows:
        votu = row["vOTU"]
        if votu not in keys:
            raise ConfigError(
                f"{path}: vOTU {votu} has no representative sequence in {catalog}", code="SEN005"
            )
        cells = [(name, value(row[name], f"{path} {votu} {name}")) for name in samples]
        present = [cell for name, cell in cells if name in selected and cell is not None]
        means[keys[votu]] = sum(present) / len(present) if present else None
    return means, samples


def diversity(run: Path, effective: dict, cohort: set[str] | None = None, *, release: Path = REPO) -> dict:
    """Mean Shannon of the run's alpha.tsv, and the matrix and policy its own status.json records."""
    selection = ordered_owner_data(release, "legacy_comparison_inputs").get("diversity")
    if selection is None or not module_enabled(effective, selection[0]):
        return {
            "table": None,
            "abundance": None,
            "policy": None,
            "mean_shannon": None,
            "mean_shannon_reason": "viral_diversity_not_enabled",
            "samples": 0,
            "not_available": 0,
        }
    owner, spec = selection
    folder = run / "results" / owner
    files = {role: stable_path(path, relative=True) for role, path in spec["files"].items()}
    status = folder / files["status"]
    if not status.is_file():
        raise ConfigError(f"{run}: {owner}'s {files['status']} is missing: {status}", code="SEN004")
    verify_native_result(status, run)
    record = json.loads(status.read_text())
    alpha_path = folder / files["table"]
    header, rows = read_table(alpha_path, run, f"{owner}'s {files['table']}")
    if cohort is not None:
        if not {"sample", "shannon"} <= set(header):
            raise ConfigError(f"{alpha_path}: expected sample and shannon columns", code="SEN002")
        available = check_identifiers(alpha_path, [row["sample"] for row in rows], "sample rows")
        if cohort - available:
            raise ConfigError(f"{alpha_path}: shared samples missing from diversity", code="SEN002")
    shannon = [
        item
        for row in rows
        if (item := value(row.get("shannon"), f"{alpha_path} {row.get('sample')}")) is not None
        and (cohort is None or row["sample"] in cohort)
    ]
    selected_count = len(rows) if cohort is None else len(cohort)
    unavailable = "no_shared_samples" if cohort == set() else "no_sample_with_shannon"
    source = record.get("abundance")
    return {
        "table": relative(alpha_path, run),
        "abundance": relative(source, run) if source else None,
        "policy": record.get("policy"),
        "mean_shannon": round(sum(shannon) / len(shannon), 4) if shannon else None,
        "mean_shannon_reason": None if shannon else unavailable,
        "samples": len(shannon),
        "not_available": selected_count - len(shannon),
    }


def headline(run: Path, cohort: set[str] | None = None) -> dict:
    run = run.resolve()
    effective, release = comparison_run_config(run)
    producer = producer_of(run, effective)
    policy, tpm_path = abundance(run, "tpm", effective, release=release)
    _, summary_path = abundance(run, "summary", effective, release=release)
    catalog, keys = sequence_keys(run, effective, release=release or REPO)
    # A reused matrix is a product of the source run; its receipt names that run.
    producer_run = producer.run.resolve()
    tpm, samples = mean_tpm(producer_run, tpm_path, keys, catalog, cohort)
    header, summary = read_table(summary_path, producer_run, "the default-policy sample_mapping_summary.tsv")
    column = RETAINED_COLUMN[policy]
    if not {"sample_id", column}.issubset(header):
        raise ConfigError(f"{summary_path}: expected sample_id and {column} columns", code="SEN002")
    summary_samples = check_identifiers(summary_path, [row["sample_id"] for row in summary], "sample rows")
    sample_axis = set(samples)
    # Breadth-filtered aggregation writes only a summary header for a genuinely empty catalog.
    empty_breadth_summary = policy == BREADTH_POLICY and not keys and not summary
    if summary_samples != sample_axis and not empty_breadth_summary:
        raise ConfigError(
            f"{summary_path}: samples differ from {tpm_path}; "
            f"missing [{', '.join(sorted(sample_axis - summary_samples)[:5])}], "
            f"unexpected [{', '.join(sorted(summary_samples - sample_axis)[:5])}]",
            code="SEN002",
        )
    retained = {}
    for row in summary:
        try:
            retained[row["sample_id"]] = int(row[column])
        except ValueError:
            raise ConfigError(
                f"{summary_path}: invalid {column} for {row['sample_id']}: {row[column]!r}",
                code="SEN002",
            ) from None
    if cohort is not None:
        retained = {sample: count for sample, count in retained.items() if sample in cohort}
    shannon = diversity(run, effective, cohort, release=release or REPO)
    observed = {key: mean for key, mean in tpm.items() if mean is not None}
    return {
        "abundance_policy": policy,
        "abundance_reused_from": str(producer_run) if producer.reused else None,
        "native_product_receipts": "verified" if has_product_receipts(run) else "unverified",
        "catalog": catalog,
        "votus": len(tpm),
        "top": sorted(observed, key=lambda key: -observed[key])[:TOP],
        "retained_votu_by_sample": retained,
        "diversity": shannon,
        "tpm": tpm,
        "sample_ids": samples,
        "samples": {
            "mean_tpm": len(samples) if cohort is None else len(cohort),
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


def compare_runs(run_a: Path, run_b: Path, *, sample_scope: str = "all") -> dict:
    if sample_scope not in {"all", "shared"}:
        raise ValueError(f"Unknown comparison sample scope: {sample_scope}")
    labels = [str(run_a), str(run_b)]
    run_a, run_b = Path(run_a).resolve(), Path(run_b).resolve()
    cohort = comparison_sample_ids(run_a) & comparison_sample_ids(run_b) if sample_scope == "shared" else None
    a, b = headline(run_a, cohort), headline(run_b, cohort)
    shared = sorted(set(a["tpm"]) & set(b["tpm"]))
    top_a, top_b = set(a["top"]), set(b["top"])
    in_both = sorted(set(a["sample_ids"]) & set(b["sample_ids"]))
    if cohort is not None and cohort != set(in_both):
        raise ConfigError("Sample overlap changed during comparison", code="SEN002")
    comparable = [key for key in shared if a["tpm"][key] is not None and b["tpm"][key] is not None]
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
        rho, reason = rank_correlation([a["tpm"][k] for k in comparable], [b["tpm"][k] for k in comparable])
        if reason:
            not_computed["mean_tpm_spearman_shared"] = reason
    describe = ("table", "abundance", "policy", "mean_shannon_reason")
    return {
        "runs": labels,
        "abundance_policy": [a["abundance_policy"], b["abundance_policy"]],
        # The source run of a reused viral_abundance (`extend --from-run`), or null for a run's own set.
        "abundance_reused_from": [a["abundance_reused_from"], b["abundance_reused_from"]],
        "catalog": [a["catalog"], b["catalog"]],
        "native_product_receipts": [a["native_product_receipts"], b["native_product_receipts"]],
        "votu_identity": VOTU_IDENTITY,
        "votus": [a["votus"], b["votus"]],
        "shared_votus": len(shared),
        "shared_votus_with_mean_tpm": len(comparable),
        "sample_scope": sample_scope,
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
            "statistics_use": STATISTICS_USE if cohort is None else SHARED_STATISTICS_USE,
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


def reused_rows(sources: list[str | None]) -> list[str]:
    if not any(sources):
        return []
    shown_sources = [f"`{source}`" if source else "this run" for source in sources]
    return [f"| Abundance computed by (A, B) | {shown_sources[0]}, {shown_sources[1]} |"]


def listed(names: list[str]) -> str:
    return ", ".join(names) if names else "none"


def write_comparison(run_a: Path, run_b: Path, out: Path, *, sample_scope: str = "all") -> list[Path]:
    data = compare_runs(run_a, run_b, sample_scope=sample_scope)
    out.mkdir(parents=True, exist_ok=True)
    report, text = out / "compare.json", out / "compare.md"
    report.write_text(json.dumps(data, indent=2) + "\n")
    missing = data["not_computed"]
    shannon = [shown(data["mean_shannon"][i], data["diversity"][i]["mean_shannon_reason"]) for i in (0, 1)]
    sets = data["sample_sets"]
    receipts = ", ".join(data["native_product_receipts"])
    lines = [
        "# Run comparison",
        "",
        f"A: `{data['runs'][0]}`  ",
        f"B: `{data['runs'][1]}`",
        "",
        "| Measure | Value |",
        "|---|---|",
        f"| Abundance policy read (A, B) | {data['abundance_policy'][0]}, {data['abundance_policy'][1]} |",
        *reused_rows(data["abundance_reused_from"]),
        f"| Catalog sequences (A, B) | `{data['catalog'][0]}`, `{data['catalog'][1]}` |",
        f"| Native product receipts (A, B) | {receipts} |",
        f"| vOTUs (A, B) | {data['votus'][0]}, {data['votus'][1]} |",
        f"| vOTUs in both (same representative sequence) | {data['shared_votus']} |",
        f"| Shared vOTUs with mean TPM in both runs | {data['shared_votus_with_mean_tpm']} |",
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
