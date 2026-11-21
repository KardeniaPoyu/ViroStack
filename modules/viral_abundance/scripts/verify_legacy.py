"""Checks of this module’s established result files."""

from collections import Counter
from pathlib import Path

from control.config import (
    ABUNDANCE_FILES,
    BREADTH_POLICY,
    DEFAULT_ABUNDANCE_COPIES,
    ConfigError,
    abundance_folder,
    abundance_layout_split,
    recorded_default_policy,
)
from control.identity import file_hash
from control.status import read_json
from lib.abundance_bundle import POLICY_FOLDER_PREFIX as COVERM_PREFIX
from verification.support import (
    EXPLICIT_POLICY,
    TPM_TOTAL,
    done,
    failure,
    not_applicable,
    samples_or_reason,
    some,
)


COUNTS = ABUNDANCE_FILES[BREADTH_POLICY]["counts"]


def check_matrix_samples(run):
    own, imported = run.abundance_matrices(), run.imported_matrices()
    per_sample = run.module_tables("viral_abundance", "sample_mapping_summary.tsv")
    per_sample += [path for path in run.module_tables("result_summary") if "sample_id" in run.table(path)[0]]
    if not (own or imported or per_sample):
        return not_applicable("no abundance matrix or per-sample table in this run")
    samples, reason = samples_or_reason(run)
    if samples is None:
        return reason
    failures, partial = [], []
    for path in own + imported:
        columns = run.matrix(path).header[1:]
        where, problems = run.show(path), []
        repeated = {name for name, count in Counter(columns).items() if count > 1}
        if repeated:
            problems.append(f"sample columns appear twice: {some(repeated)}")
        if set(columns) - samples:
            problems.append(f"columns that are not samples of the run: {some(set(columns) - samples)}")
        if samples - set(columns) and path in own:
            problems.append(f"samples of the run without a column: {some(samples - set(columns))}")
        elif samples - set(columns):
            partial.append(where)  # result_summary accepts imported matrices of some of the samples
        if problems:
            failures.append(failure(where, "; ".join(problems)))
    for path in per_sample:
        unknown = run.table(path)[1].get("sample_id", set()) - samples - {""}
        if unknown:
            failures.append(
                failure(run.show(path), f"sample_id values that are not samples: {some(unknown)}")
            )
    detail = f"{len(own + imported)} matrices, {len(per_sample)} per-sample tables; {len(samples)} samples"
    if partial:
        detail += f"; imported matrices of some samples only: {some(partial)}"
    return done(detail, failures)


def check_default_copies(run):
    """The unprefixed matrices of results/viral_abundance/ are byte copies of the default policy's (B4-D5)."""
    folder = run.results / "viral_abundance"
    record = read_json(folder / "status.json")
    if record is None or "default_policy" not in record:
        if run.enabled("viral_abundance") and not (folder / "status.json").is_file():
            return done("not checked", [failure(run.show(folder / "status.json"), "missing")])
        return not_applicable(
            "no copies of a default policy: viral_abundance is not in this run, or its release kept "
            "breadth_filtered at the unprefixed names (before decision B4-D5)"
        )
    where, policy = run.show(folder / "status.json"), record["default_policy"]
    failures = []
    try:
        source = abundance_folder(policy)
    except ConfigError as exc:
        return done("not checked", [failure(where, str(exc))])
    if str(record.get("source") or "").rstrip("/") != source:
        failures.append(failure(where, f"source {record.get('source')!r}; policy {policy} writes {source}/"))
    try:
        default = recorded_default_policy(run.effective)
    except ValueError as exc:
        failures.append(failure(where, str(exc)))
    else:
        if default != policy:
            failures.append(
                failure(where, f"default_policy {policy}; the run's configuration names {default}")
            )
    copied = list(record.get("copied_files") or [])
    expected = {ABUNDANCE_FILES[policy][key] for key in DEFAULT_ABUNDANCE_COPIES}
    if expected - set(copied):
        failures.append(failure(where, f"copied_files lacks {some(expected - set(copied))}"))
    for name in copied:
        copy, original = folder / name, folder / source / name
        if not copy.is_file() or not original.is_file():
            failures.append(failure(run.show(copy), f"missing, or {run.show(original)} missing"))
        elif file_hash(copy) != file_hash(original):
            failures.append(failure(run.show(copy), f"differs from {run.show(original)}"))
    return done(f"{len(copied)} files copied from {source}/ (default_policy {policy})", failures)


def matrix_policy(run, path):
    """The policy of a TPM matrix under results/viral_abundance/, from its folder (and the unprefixed
    copies' status.json; before decision B4-D5 the unprefixed names held breadth_filtered)."""
    folder = path.parent
    if folder.name == BREADTH_POLICY:
        return BREADTH_POLICY
    if folder.name.startswith(COVERM_PREFIX):
        return folder.name.removeprefix(COVERM_PREFIX)
    if folder == run.results / "viral_abundance":
        if not abundance_layout_split(folder):
            return BREADTH_POLICY
        return str((read_json(folder / "status.json") or {}).get("default_policy") or "unknown")
    return "unknown"


def tpm_matrices(run):
    """(path, policy, counts matrix of the same set) of every TPM matrix: the run's own and imported."""
    tpm = ABUNDANCE_FILES[BREADTH_POLICY]["tpm"]
    own = [path for path in run.abundance_matrices() if path.name == tpm]
    found = [(path, matrix_policy(run, path), path.with_name(COUNTS)) for path in own]
    located = run.summary_matrices()
    if "tpm" in located and not located["tpm"][1]:
        counts = located.get("counts", (Path(), True))[0]
        found.append((located["tpm"][0], EXPLICIT_POLICY, counts))
    return found


def tpm_problems(run, matrix, policy, counts):
    totals = None
    if counts.is_file() and not run.matrix(counts).bad:
        totals = dict(zip(run.matrix(counts).header[1:], run.matrix(counts).sums))
    problems = []
    for sample, total in zip(matrix.header[1:], matrix.sums):
        if total <= run.tolerance:
            if totals is not None and (totals.get(sample) or 0) > 0:
                problems.append(f"{sample} sums to 0, but {counts.name} counts {totals[sample]:g} reads")
        elif policy == BREADTH_POLICY and abs(total - TPM_TOTAL) > run.tolerance:
            problems.append(f"{sample} sums to {total:.6f}, not 1e6 or 0")
        elif total > TPM_TOTAL + run.tolerance:
            problems.append(f"{sample} sums to {total:.6f}, more than 1e6")
    return problems


def check_tpm_sums(run):
    matrices = tpm_matrices(run)
    if not matrices:
        return not_applicable("no TPM matrix in this run")
    failures = []
    for path, policy, counts in matrices:
        where = run.show(path)
        if not path.is_file():
            failures.append(failure(where, "missing"))
            continue
        matrix = run.matrix(path)
        if matrix.bad:
            failures.append(
                failure(where, f"{len(matrix.bad)} cells are not numbers of 0 or more: {some(matrix.bad)}")
            )
            continue
        problems = tpm_problems(run, matrix, policy, counts)
        if problems:
            failures.append(failure(where, f"policy {policy}: {some(problems)}"))
    detail = (
        f"{len(matrices)} TPM matrices; each column sums to 1e6 or 0 under breadth_filtered, to at most 1e6 "
        "under a CoverM policy or an imported set (set to 0 below the breadth rule, not renormalised: "
        f"risk R14); 0 only with zero counts; tolerance {run.tolerance:g} TPM"
    )
    return done(detail, failures)
