"""Read-only check of a finished run against the four result contracts of decision B5-D4.

    python scripts/verify_contracts.py --run RUN [--json] [--tpm-tolerance TPM] [--require-product-receipts]

The contracts are checked on the files a finished run has, by this script and its tests, never by a step
inside the rules (goal audit-batch5, B5-D4):

1. Sequence and region identity: representative IDs and sequences are unique; every vOTU ID of the
   abundance matrices, joined tables, clusters and annotation tables is a representative; clusters
   and members obey catalogs/membership.py; CheckV region coordinates lie within their parent sequence.
2. Sample-to-carrier relation: each abundance matrix has one column per sample of the run's samples table;
   a member's sample is a sample of the run or empty (an unattributed global candidate, audit V50); the
   positive samples of AMG gene tables are samples of the run.
3. Abundance set: the four joined matrices are one set (its status.json and sources.tsv
   agree; identical vOTUs and samples, audit V48); the unprefixed copies are the default policy's files;
   TPM columns sum to 1e6 or 0 (breadth_filtered) or to at most 1e6 (CoverM and imported matrices, which
   are not renormalised after the breadth rule: risk R14), and to 0 only where no read was counted.
4. Execution status: every status record under results/ holds a state lib/states.py reads (a public word,
   or an older word it translates, which is listed); the summary state columns and records hold
   public words only (decision B5-D4).

A check whose inputs the run does not have (its module is not in the run) is "not applicable". Nothing is
written; the report goes to stdout (text, or JSON with --json). Exit code 0 when no check failed, 1 when
one failed (each failure names its file and reason), 2 when RUN is not a run directory.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import sys
from collections import defaultdict, namedtuple
from functools import cached_property, partial
from pathlib import Path

from control.config import (  # noqa: E402
    SUMMARY_MATRICES,
    ConfigError,
    resolve,
)
from control.errors import ControlError, render_error  # noqa: E402
from control.identity import IdentityError  # noqa: E402
from control.products import receipt_issues  # noqa: E402
from control.sensitivity import catalog_fasta  # noqa: E402
from control.status import (  # noqa: E402
    effective_config,
    inspect_guard,
    list_attempts,
    read_json,
    recorded_samples,
    selected_modules,
)
from lib.fasta import read_fasta  # noqa: E402
from verification.registry import required_receipt_paths, declared_checks, legacy_input_layouts
from verification.support import (
    PASS,
    FAIL,
    NOT_APPLICABLE,
    VOTU_COLUMNS,
    done,
    failure,
    is_state_column,
    number,
    tsv_rows,
    check_status_records,
)
from lib.states import COMPLETED

SCHEMA = "virostack.contracts/1"
LABELS = {PASS: "PASS", FAIL: "FAIL", NOT_APPLICABLE: "not applicable"}
CONTRACTS = {
    "identity": "1. Sequence and region identity",
    "samples": "2. Sample-to-carrier relation",
    "abundance_set": "3. Abundance set and its source",
    "execution_status": "4. Execution status",
}
# Default tolerance of a TPM column sum, in TPM. The workflow writes six decimals, so rounding moves a
# column sum by at most 0.5 TPM per million vOTUs; an imported matrix with fewer decimals may need more.
TPM_TOLERANCE = 1.0
SHOWN = 20  # failures printed per check in the text report; --json has all of them
READ_COLUMNS = {"vOTU", "votu", "scaffold", "contig_id", "parent_id", "positive_samples", "sample_id"}.union(
    *VOTU_COLUMNS.values()
)

Catalog = namedtuple("Catalog", "path records problems repeated shared")
Matrix = namedtuple("Matrix", "header ids sums bad")
Samples = namedtuple("Samples", "ids columns state why")
Summary = namedtuple("Summary", "status sources problems")


class Run:
    """A finished run's records, read once. Paths it hands out are under RUN or recorded by the run."""

    def __init__(self, path, tolerance=TPM_TOLERANCE):
        self.run = Path(path).resolve()
        self.results = self.run / "results"
        attempts = list_attempts(self.run, inspect_guard(self.run))
        self.attempt = attempts[-1] if attempts else None
        self.effective = effective_config(self.run, self.attempt) or {}
        self.modules = set(selected_modules(self.run, self.attempt))
        recorded = (self.effective.get("run") or {}).get("directory")
        self.recorded_run = Path(recorded) if recorded else None
        self.project = (self.effective.get("project") or {}).get("root") or str(self.run)
        self.tolerance = tolerance
        self._tables, self._matrices = {}, {}

    def enabled(self, module):
        return module in self.modules

    def show(self, path):
        path = Path(path)
        return str(path.relative_to(self.run)) if path.is_relative_to(self.run) else str(path)

    def locate(self, recorded):
        """(path to read, inside the run) of a path the run recorded: a path under the run's recorded
        directory is read from this RUN, which may have been moved or copied since."""
        path = Path(recorded)
        for root in (self.recorded_run, self.run):
            if root is not None and path.is_relative_to(root):
                return self.run / path.relative_to(root), True
        return path, False

    def parameter(self, module, *keys):
        value = ((self.effective.get("modules") or {}).get(module) or {}).get("parameters")
        for key in keys:
            value = value.get(key) if isinstance(value, dict) else None
        return value

    def external(self, value):
        """A path a module parameter names, resolved against project.root as the configuration does."""
        if not isinstance(value, str) or not value.strip():
            return None
        return resolve(value, self.project)

    @cached_property
    def catalog(self):
        """The representatives (Catalog), or None when the run has no catalog.

        The declared representative file or configured input, found as
        `compare` finds them (control/sensitivity.py: an import keeps the content the run recorded)."""
        if "catalog" not in INPUT_LAYOUTS:
            return None
        owner, layout = INPUT_LAYOUTS["catalog"]
        imported = (self.effective.get("inputs") or {}).get(layout["input"])
        own = self.results / owner / layout["files"]["sequence"]
        if not self.enabled(owner) and not imported:
            return None
        try:
            path = catalog_fasta(self.run, self.effective)
        except (ConfigError, IdentityError) as exc:
            return Catalog(own if self.enabled(owner) else Path(imported), {}, [str(exc)], set(), [])
        records, repeated, owners = {}, set(), defaultdict(list)
        try:
            for identifier, sequence in read_fasta(path):
                digest = hashlib.sha256(sequence.upper().encode()).hexdigest()
                if identifier in records:
                    repeated.add(identifier)
                records[identifier] = len(sequence)
                owners[digest].append(identifier)
        except (OSError, ValueError, EOFError) as exc:
            return Catalog(path, {}, [f"not readable as FASTA: {exc}"], set(), [])
        shared = [names for names in owners.values() if len(set(names)) > 1]
        return Catalog(path, records, [], repeated, shared)

    @cached_property
    def samples(self):
        """The sample IDs and columns of the samples table the latest attempt recorded."""
        path = self.effective.get("samples")
        if not path:
            return Samples(None, set(), NOT_APPLICABLE, "the run records no samples table")
        if not Path(path).is_file():
            return Samples(None, set(), FAIL, f"the run's samples table is not readable: {path}")
        try:
            rows = recorded_samples(self.effective)
        except (OSError, KeyError, ValueError, csv.Error) as exc:
            return Samples(None, set(), FAIL, f"the run's samples table {path} cannot be read: {exc!r}")
        columns = {column for row in rows.values() for column in row}
        return Samples(set(rows), columns, PASS, "")

    @cached_property
    def summary(self):
        """Status and source rows of the declared historical summary layout."""
        if "summary" not in INPUT_LAYOUTS:
            return None
        owner, layout = INPUT_LAYOUTS["summary"]
        folder = self.results / owner
        if not self.enabled(owner) and not folder.is_dir():
            return None
        problems = []
        status_path = folder / layout["files"]["status"]
        sources_path = folder / layout["files"]["sources"]
        status = read_json(status_path)
        if status is None:
            problems.append(failure(self.show(status_path), "missing or not a JSON object"))
        sources = None
        if sources_path.is_file():
            sources = tsv_rows(sources_path)[1]
        else:
            problems.append(failure(self.show(sources_path), "missing"))
        return Summary(status, sources, problems)

    def summary_matrices(self):
        """{metric: (path, inside the run)} of the four matrices the summary joined; {} without them."""
        summary = self.summary
        if summary is None or summary.problems or summary.status.get("abundance") != COMPLETED:
            return {}
        rows = {row.get("source"): row for row in summary.sources}
        return {
            metric: self.locate(rows[metric]["path"])
            for metric in SUMMARY_MATRICES
            if (rows.get(metric) or {}).get("path")
        }

    def imported_matrices(self):
        return [path for path, inside in self.summary_matrices().values() if not inside and path.is_file()]

    def abundance_matrices(self):
        """Each matrix matching the producer's legacy filename pattern."""
        if "abundance_matrices" not in INPUT_LAYOUTS:
            return []
        owner, layout = INPUT_LAYOUTS["abundance_matrices"]
        folder = self.results / owner
        return sorted(folder.rglob(layout["pattern"])) if folder.is_dir() else []

    def module_tables(self, module, pattern="*.tsv"):
        folder = self.results / module
        return sorted(folder.rglob(pattern)) if folder.is_dir() else []

    def table(self, path):
        """(columns, {column: distinct values}) of a TSV for the ID, sample and state columns; cached."""
        path = Path(path)
        if path not in self._tables:
            with path.open(newline="", encoding="utf-8") as handle:
                reader = csv.DictReader(handle, delimiter="\t")
                columns = list(reader.fieldnames or [])
                wanted = [column for column in columns if column in READ_COLUMNS or is_state_column(column)]
                values = {column: set() for column in wanted}
                for row in reader if wanted else ():  # a native tool table without such columns is not read
                    protein = row.get("entity_type") == "protein"
                    for column in wanted:
                        if not (protein and column == "parent_id"):
                            values[column].add(row.get(column) or "")
            self._tables[path] = (columns, values)
        return self._tables[path]

    def matrix(self, path):
        """Header, vOTU IDs, column sums and unreadable cells of a vOTU x sample matrix; cached."""
        path = Path(path)
        if path not in self._matrices:
            ids, bad = [], []
            with path.open(newline="", encoding="utf-8") as handle:
                rows = csv.reader(handle, delimiter="\t")
                header = next(rows, [])
                sums = [0.0] * max(len(header) - 1, 0)
                for line, row in enumerate(rows, start=2):
                    if not row:
                        continue
                    if len(row) != len(header):
                        bad.append(f"line {line}: {len(row)} fields, the header has {len(header)}")
                        continue
                    ids.append(row[0])
                    for index, text in enumerate(row[1:]):
                        value = number(text)
                        if value is None or value < 0:
                            bad.append(f"{row[0]}/{header[index + 1]}: {text!r}")
                        else:
                            sums[index] += value
            self._matrices[path] = Matrix(header, ids, sums, bad)
        return self._matrices[path]

    def membership_files(self):
        """(clusters, members, membership.tsv or None) of the run's vOTU membership, or None.

        Prefer the declared catalog output, then the summary's recorded membership import."""
        if "catalog" in INPUT_LAYOUTS:
            owner, layout = INPUT_LAYOUTS["catalog"]
            paths = tuple(
                self.results / owner / layout["files"][role] for role in ("clusters", "members", "membership")
            )
            if self.enabled(owner) or paths[0].is_file():
                return paths
        if "summary" in INPUT_LAYOUTS:
            owner, layout = INPUT_LAYOUTS["summary"]
            imports = self.parameter(owner, layout["imports"]) or {}
            clusters, members = self.external(imports.get("clusters")), self.external(imports.get("members"))
            if self.enabled(owner) and clusters and members:
                return clusters, members, None
        return None


REPO = Path(__file__).resolve().parents[3]
INPUT_LAYOUTS = legacy_input_layouts(REPO)
CHECKS = declared_checks(
    REPO, ((120, "execution_status", "status_records", check_status_records),), CONTRACTS
)


def check_receipted_products(run, *, additional=()):
    if (run.attempt or {}).get("state") != "succeeded":
        return done(
            "completed-product integrity", [failure("provenance/attempts", "latest attempt must succeed")]
        )
    required = set(additional)
    required.update(required_receipt_paths(REPO, run.modules))
    for path in run.abundance_matrices():
        required.add(run.show(path))
    failures = [failure(path, reason) for path, reason in receipt_issues(run.run, required)]
    return done(
        "completed-product files and directory inventories, including required catalog and summary products",
        failures,
    )


def build_report(run_dir, tolerance=TPM_TOLERANCE, *, require_product_receipts=False, required_results=()):
    run = Run(run_dir, tolerance)
    checks = []
    checks_to_run = CHECKS
    if require_product_receipts:
        checker = partial(check_receipted_products, additional=required_results)
        checks_to_run += (("identity", "product_receipts", checker),)
    for contract, name, check in checks_to_run:
        try:
            state, detail, failures = check(run)
        except (OSError, ValueError, csv.Error) as exc:  # an unreadable input fails its check, not the report
            state, detail = FAIL, "its inputs could not be read"
            failures = [failure("", f"{type(exc).__name__}: {exc}")]
        item = {"contract": contract, "check": name, "result": state, "detail": detail}
        if failures:
            item["failures"] = failures
        checks.append(item)
    return {
        "schema": SCHEMA,
        "run": str(run.run),
        "attempt": (run.attempt or {}).get("attempt"),
        "attempt_state": (run.attempt or {}).get("state"),
        "tpm_tolerance": tolerance,
        "checks": checks,
        "summary": {state: sum(item["result"] == state for item in checks) for state in LABELS},
    }


def render(report):
    counts = report["summary"]
    lines = [
        f"Contract check (decision B5-D4) of {report['run']}",
        f"Latest attempt: {report['attempt']} ({report['attempt_state']})",
        f"Checks: {counts[PASS]} pass, {counts[FAIL]} fail, {counts[NOT_APPLICABLE]} not applicable",
    ]
    if report["attempt_state"] != "succeeded":
        lines.append(
            "Note: the latest attempt has not succeeded; files of unfinished modules are reported missing."
        )
    for contract, title in {**CONTRACTS, **report.get("contract_titles", {})}.items():
        lines += ["", title]
        for item in (item for item in report["checks"] if item["contract"] == contract):
            lines.append(f"  {LABELS[item['result']]}  {item['check']}: {item['detail']}")
            failures = item.get("failures", [])
            for entry in failures[:SHOWN]:
                where = f"{entry['file']}: " if entry["file"] else ""
                lines.append(f"    - {where}{entry['reason']}")
            if len(failures) > SHOWN:
                lines.append(f"    - ... and {len(failures) - SHOWN} more (all of them in --json)")
    lines += [
        "",
        "A pass means the contracts hold for the files named, not scientific acceptance of the results.",
    ]
    return "\n".join(lines) + "\n"


def main(argv=None, *, reporter=build_report):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--run", required=True, type=Path, help="finished run directory (only read)")
    parser.add_argument("--json", action="store_true", help="print the report as JSON instead of text")
    parser.add_argument(
        "--tpm-tolerance",
        type=float,
        default=TPM_TOLERANCE,
        metavar="TPM",
        help=f"allowed difference of a TPM column sum, in TPM (default {TPM_TOLERANCE:g})",
    )
    parser.add_argument(
        "--require-product-receipts",
        action="store_true",
        help="Require a succeeded attempt and verify completed-product files and directory inventories",
    )
    args = parser.parse_args(argv)
    if not math.isfinite(args.tpm_tolerance) or args.tpm_tolerance < 0:
        parser.error("--tpm-tolerance must be a number of 0 or more")
    run = args.run.resolve()
    if not (run / "provenance/run.json").is_file():
        error = ControlError(f"Not a run directory: {run}", code="IDN001")
        print("\n".join(render_error(error, run=run)), file=sys.stderr)
        return 2
    report = reporter(run, args.tpm_tolerance, require_product_receipts=args.require_product_receipts)
    sys.stdout.write(json.dumps(report, indent=2, sort_keys=True) + "\n" if args.json else render(report))
    return 1 if report["summary"][FAIL] else 0
