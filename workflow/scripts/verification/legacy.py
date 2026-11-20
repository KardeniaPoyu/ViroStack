"""Read-only check of a finished run against the four result contracts of decision B5-D4.

    python scripts/verify_contracts.py --run RUN [--json] [--tpm-tolerance TPM] [--require-product-receipts]

The contracts are checked on the files a finished run has, by this script and its tests, never by a step
inside the rules (goal audit-batch5, B5-D4):

1. Sequence and region identity: representative IDs and sequences are unique; every vOTU ID of the
   abundance matrices, result_summary tables, clusters and annotation tables is a representative; clusters
   and members obey catalogs/membership.py; CheckV region coordinates lie within their parent sequence.
2. Sample-to-carrier relation: each abundance matrix has one column per sample of the run's samples table;
   a member's sample is a sample of the run or empty (an unattributed global candidate, audit V50); the
   positive samples of AMG gene tables are samples of the run.
3. Abundance set: the four matrices result_summary joined are one set (its status.json and sources.tsv
   agree; identical vOTUs and samples, audit V48); the unprefixed copies are the default policy's files;
   TPM columns sum to 1e6 or 0 (breadth_filtered) or to at most 1e6 (CoverM and imported matrices, which
   are not renormalised after the breadth rule: risk R14), and to 0 only where no read was counted.
4. Execution status: every status record under results/ holds a state lib/states.py reads (a public word,
   or an older word it translates, which is listed); result_summary's state columns and records hold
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
from collections import Counter, defaultdict, namedtuple
from functools import cached_property, partial
from pathlib import Path

from catalogs import membership  # noqa: E402
from control.config import (  # noqa: E402
    ABUNDANCE_FILES,
    BREADTH_POLICY,
    DEFAULT_ABUNDANCE_COPIES,
    SUMMARY_MATRICES,
    ConfigError,
    abundance_folder,
    abundance_layout_split,
    recorded_default_policy,
    resolve,
)
from control.errors import ControlError, render_error  # noqa: E402
from control.identity import IdentityError, file_hash  # noqa: E402
from control.products import receipt_issues  # noqa: E402
from control.sensitivity import catalog_fasta  # noqa: E402
from control.status import (  # noqa: E402
    effective_config,
    inspect_guard,
    is_status_name,
    list_attempts,
    read_json,
    recorded_samples,
    recorded_state,
    selected_modules,
)
from lib.fasta import read_fasta  # noqa: E402
from lib.states import COMPLETED, DISABLED, LEGACY, PUBLIC  # noqa: E402

SCHEMA = "virostack.contracts/1"
PASS, FAIL, NOT_APPLICABLE = "pass", "fail", "not_applicable"
LABELS = {PASS: "PASS", FAIL: "FAIL", NOT_APPLICABLE: "not applicable"}
CONTRACTS = {
    "identity": "1. Sequence and region identity",
    "samples": "2. Sample-to-carrier relation",
    "abundance_set": "3. Abundance set and its source",
    "execution_status": "4. Execution status",
}
TPM_TOTAL = 1e6
# Default tolerance of a TPM column sum, in TPM. The workflow writes six decimals, so rounding moves a
# column sum by at most 0.5 TPM per million vOTUs; an imported matrix with fewer decimals may need more.
TPM_TOLERANCE = 1.0
EXAMPLES = 5
SHOWN = 20  # failures printed per check in the text report; --json has all of them
NO_VALUE = {"", "NA"}
# Columns that name a vOTU in each module's tables (docs/usage/data-dictionary.md, "How the tables join").
# In viral_annotation's evidence rows of entity_type protein, parent_id names a protein: those are skipped.
VOTU_COLUMNS = {
    "result_summary": ("votu", "scaffold"),
    "amg_evidence": ("scaffold",),
    "contamination_flags": ("votu",),
    "catalog_quality": ("contig_id",),
    "viral_annotation": ("parent_id",),
}
READ_COLUMNS = {"vOTU", "votu", "scaffold", "contig_id", "parent_id", "positive_samples", "sample_id"}
# A *_state column that is not a result state: an AMG carrier's CheckV contamination class.
NOT_RESULT_STATES = {"checkv_contamination_state"}
SUMMARY_STATUS_KEYS = ("state", "abundance", "lifestyle", "host")
COVERM_PREFIX = "coverm_"
EXPLICIT_POLICY = "explicit"
THIS_RUN, IMPORTED = "this_run", "imported"
COUNTS = ABUNDANCE_FILES[BREADTH_POLICY]["counts"]
SOURCES = "results/result_summary/sources.tsv"
SUMMARY_STATUS = "results/result_summary/status.json"

Catalog = namedtuple("Catalog", "path records problems repeated shared")
Matrix = namedtuple("Matrix", "header ids sums bad")
Samples = namedtuple("Samples", "ids columns state why")
Summary = namedtuple("Summary", "status sources problems")


def some(names, limit=EXAMPLES):
    listed = sorted(str(name) for name in names)
    more = f" (and {len(listed) - limit} more)" if len(listed) > limit else ""
    return ", ".join(listed[:limit]) + more


def failure(file, reason):
    return {"file": str(file), "reason": reason}


def done(detail, failures):
    return (FAIL if failures else PASS), detail, failures


def not_applicable(why):
    return NOT_APPLICABLE, why, []


def number(text):
    try:
        value = float(text)
    except (TypeError, ValueError):
        return None
    return value if math.isfinite(value) else None


def integer(text):
    try:
        return int(str(text).strip())
    except (TypeError, ValueError):
        return None


def is_state_column(column):
    return column == "state" or column.endswith("_state")


def tsv_rows(path):
    with Path(path).open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return list(reader.fieldnames or []), list(reader)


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

        The run's own representatives.fna when viral_catalog ran, else inputs.viral_catalog, found as
        `compare` finds them (control/sensitivity.py: an import keeps the content the run recorded)."""
        imported = (self.effective.get("inputs") or {}).get("viral_catalog")
        own = self.results / "viral_catalog/representatives.fna"
        if not self.enabled("viral_catalog") and not imported:
            return None
        try:
            path = catalog_fasta(self.run, self.effective)
        except (ConfigError, IdentityError) as exc:
            return Catalog(
                own if self.enabled("viral_catalog") else Path(imported), {}, [str(exc)], set(), []
            )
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
        """result_summary's status.json and sources.tsv rows; None when the run has no result_summary."""
        folder = self.results / "result_summary"
        if not self.enabled("result_summary") and not folder.is_dir():
            return None
        problems = []
        status = read_json(folder / "status.json")
        if status is None:
            problems.append(failure(SUMMARY_STATUS, "missing or not a JSON object"))
        sources = None
        if (folder / "sources.tsv").is_file():
            sources = tsv_rows(folder / "sources.tsv")[1]
        else:
            problems.append(failure(SOURCES, "missing"))
        return Summary(status, sources, problems)

    def summary_matrices(self):
        """{metric: (path, inside the run)} of the four matrices result_summary joined; {} without them."""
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
        """Every vOTU x sample matrix under results/viral_abundance/ (votu_*.tsv at any depth)."""
        folder = self.results / "viral_abundance"
        return sorted(folder.rglob("votu_*.tsv")) if folder.is_dir() else []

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

        The run's own catalog when viral_catalog ran, else the clusters and members result_summary
        imported (result_summary.imports)."""
        folder = self.results / "viral_catalog"
        if self.enabled("viral_catalog") or (folder / "clusters.tsv").is_file():
            return folder / "clusters.tsv", folder / "members.tsv", folder / "membership.tsv"
        imports = self.parameter("result_summary", "imports") or {}
        clusters, members = self.external(imports.get("clusters")), self.external(imports.get("members"))
        if self.enabled("result_summary") and clusters and members:
            return clusters, members, None
        return None


NO_CATALOG = "the run has no catalog: viral_catalog is not in the run and inputs.viral_catalog is not set"
NO_SUMMARY = "result_summary is not in this run"


# Contract 1: sequence and region identity


def check_representatives(run):
    catalog = run.catalog
    if catalog is None:
        return not_applicable(NO_CATALOG)
    where = run.show(catalog.path)
    if catalog.problems:
        return done(f"{where}: not read", [failure(where, problem) for problem in catalog.problems])
    failures = []
    if catalog.repeated:
        reason = f"{len(catalog.repeated)} representative IDs appear more than once: {some(catalog.repeated)}"
        failures.append(failure(where, reason))
    if catalog.shared:
        groups = ["=".join(sorted(names)) for names in catalog.shared]
        reason = "vOTUs are told apart by their representative sequence (compare, audit V55), but"
        failures.append(failure(where, f"{reason} {len(groups)} sequences represent several: {some(groups)}"))
    return done(f"{where}: {len(catalog.records)} representatives", failures)


def votu_sources(run):
    """(file, vOTU IDs, problem) of every table of the run that names vOTUs."""
    sources = []
    for path in run.abundance_matrices() + run.imported_matrices():
        matrix = run.matrix(path)
        problem = None if matrix.header[:1] == ["vOTU"] else "the first column is not vOTU"
        sources.append((path, set(matrix.ids), problem))
    tables = [(module, path) for module in VOTU_COLUMNS for path in run.module_tables(module)]
    genes = run.external(run.parameter("result_summary", "extensions", "amg_genes"))
    if genes is not None and genes.is_file():
        tables.append(("amg_evidence", genes))
    for module, path in tables:
        columns, values = run.table(path)
        named = [column for column in VOTU_COLUMNS[module] if column in columns]
        if named:
            sources.append((path, set().union(*(values[column] for column in named)) - {""}, None))
    files = run.membership_files()
    if files is not None and files[0].is_file():
        try:
            heads = {representative for representative, _ in membership.read_clusters(files[0])}
        except ValueError:
            heads = set()  # membership_rules reports the unreadable table
        sources.append((files[0], heads, None))
    if files is not None and files[2] is not None and files[2].is_file():
        columns, rows = tsv_rows(files[2])
        sources.append((files[2], {row.get("representative_id") or "" for row in rows} - {""}, None))
    return sources


def check_votu_ids(run):
    catalog = run.catalog
    if catalog is None:
        return not_applicable(NO_CATALOG)
    if catalog.problems:
        reason = "the representatives cannot be read, so no vOTU ID was checked"
        return done("not checked", [failure(run.show(catalog.path), reason)])
    known = set(catalog.records)
    sources = votu_sources(run)
    if not sources:
        return not_applicable("no table of this run names vOTUs")
    failures = []
    for path, ids, problem in sources:
        where = run.show(path)
        if problem:
            failures.append(failure(where, problem))
        unknown = ids - known
        if unknown:
            reason = f"{len(unknown)} vOTU IDs are not representatives of {run.show(catalog.path)}"
            failures.append(failure(where, f"{reason}: {some(unknown)}"))
    return done(f"{len(sources)} tables checked against {len(known)} representatives", failures)


def check_membership(run):
    files = run.membership_files()
    if files is None:
        return not_applicable(
            "the run has no clusters and members: viral_catalog is not in the run and result_summary "
            "imports none"
        )
    clusters, members, pairs = files
    missing = [failure(run.show(path), "missing") for path in (clusters, members) if not path.is_file()]
    if missing:
        return done("not checked", missing)
    where, manifest_where = run.show(clusters), run.show(members)
    try:
        listed = membership.read_clusters(clusters)
    except ValueError as exc:
        return done("not checked", [failure(where, str(exc))])
    try:
        manifest = membership.read_manifest(members)
    except ValueError as exc:
        return done("not checked", [failure(manifest_where, str(exc))])
    failures = []
    try:
        membership.check(listed, manifest, where, manifest_where)
    except ValueError as exc:
        failures.append(failure(where, str(exc)))
    catalog = run.catalog
    if catalog is not None and not catalog.problems:
        alone = set(catalog.records) - {representative for representative, _ in listed}
        if alone:
            failures.append(
                failure(where, f"{len(alone)} representatives head no cluster line: {some(alone)}")
            )
    if pairs is not None:
        failures += membership_pairs(run, pairs, listed)
    count = sum(len(names) for _, names in listed)
    return done(
        f"{where}: {len(listed)} vOTUs, {count} members; {manifest_where}: {len(manifest)} rows", failures
    )


def membership_pairs(run, path, listed):
    """membership.tsv holds exactly the (representative, member) pairs of clusters.tsv."""
    if not path.is_file():
        return [failure(run.show(path), "missing")]
    columns, rows = tsv_rows(path)
    if not {"representative_id", "member_id"} <= set(columns):
        return [failure(run.show(path), "no representative_id and member_id columns")]
    found = Counter((row["representative_id"], row["member_id"]) for row in rows)
    expected = Counter((representative, member) for representative, names in listed for member in names)
    if found == expected:
        return []
    differ = [f"{a}->{b}" for a, b in (found - expected) + (expected - found)]
    return [failure(run.show(path), f"{len(differ)} pairs differ from clusters.tsv: {some(differ)}")]


def quality_regions(path):
    """(regions, problems) of one viral_quality decisions.tsv against its first CheckV pass.

    Coordinates are 1-based and inclusive (CheckV's START-END/LENGTH); the parent's length is its
    contig_length in quality_summary.tsv of the same folder."""
    lengths = {}
    quality = path.with_name("quality_summary.tsv")
    if quality.is_file():
        lengths = {
            row.get("contig_id") or "": integer(row.get("contig_length")) for row in tsv_rows(quality)[1]
        }
    columns, rows = tsv_rows(path)
    needed = {"contig_id", "parent_contig_id", "region_start", "region_end"}
    if rows and not needed <= set(columns):
        return 0, [f"no {', '.join(sorted(needed - set(columns)))} column"]
    problems = []
    for row in rows:
        name, parent = row["contig_id"], row["parent_contig_id"]
        start, end, total = integer(row["region_start"]), integer(row["region_end"]), lengths.get(parent)
        if total is None:
            problems.append(f"{name}: parent {parent} has no contig_length in quality_summary.tsv")
        elif start is None or end is None or not 1 <= start <= end <= total:
            span = f"{row['region_start']}-{row['region_end']}"
            problems.append(f"{name}: region {span} is not within its parent {parent} (1-{total})")
        elif (row.get("coordinates") or "").strip() not in ("", f"{start}-{end}/{total}"):
            problems.append(f"{name}: coordinates {row['coordinates']} but region {start}-{end}/{total}")
        elif "length" in row and integer(row["length"]) != end - start + 1:
            problems.append(f"{name}: length {row['length']} but region {start}-{end}")
    return len(rows), problems


def contamination_regions(path, lengths):
    """(regions, problems) of catalog_quality's CheckV contamination.tsv: every region_coords_bp span
    lies within contig_length, which is the representative's length."""
    problems, count = [], 0
    for row in tsv_rows(path)[1]:
        contig, total = row.get("contig_id") or "", integer(row.get("contig_length"))
        if contig in lengths and total != lengths[contig]:
            problems.append(
                f"{contig}: contig_length {row.get('contig_length')}, representative {lengths[contig]} bp"
            )
        spans = (row.get("region_coords_bp") or "").strip()
        for span in [] if spans in NO_VALUE else spans.split(","):
            count += 1
            low, _, high = span.partition("-")
            low, high = integer(low), integer(high)
            if total is None or low is None or high is None or not 1 <= low <= high <= total:
                problems.append(f"{contig}: region {span} is not within 1-{row.get('contig_length')}")
    return count, problems


def check_regions(run):
    failures, files, regions = [], 0, 0
    decisions = sorted((run.results / "viral_quality").glob("*/decisions.tsv"))
    if run.enabled("viral_quality") and not decisions:
        failures.append(failure("results/viral_quality", "viral_quality is in the run but no decisions.tsv"))
    tables = [(path, quality_regions) for path in decisions]
    contamination = run.results / "catalog_quality/contamination.tsv"
    if contamination.is_file():
        catalog = run.catalog
        lengths = catalog.records if catalog is not None else {}
        tables.append((contamination, lambda path: contamination_regions(path, lengths)))
    elif run.enabled("catalog_quality"):
        failures.append(failure(run.show(contamination), "missing (catalog_quality is in the run)"))
    if not tables and not failures:
        return not_applicable("no CheckV region table: viral_quality and catalog_quality are not in this run")
    for path, read in tables:
        count, problems = read(path)
        files, regions = files + 1, regions + count
        if problems:
            failures.append(
                failure(run.show(path), f"{len(problems)} regions break the rule: {some(problems)}")
            )
    return done(f"{regions} sequences or regions in {files} CheckV tables", failures)


# Contract 2: sample-to-carrier relation


def samples_or_reason(run):
    samples = run.samples
    if samples.ids is not None:
        return samples.ids, None
    failures = [failure(run.effective.get("samples") or "", samples.why)] if samples.state == FAIL else []
    return None, (samples.state, samples.why, failures)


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


def check_member_samples(run):
    files = run.membership_files()
    if files is None or not files[1].is_file():
        return not_applicable("the run has no member manifest (members.tsv)")
    samples, reason = samples_or_reason(run)
    if samples is None:
        return reason
    columns, rows = tsv_rows(files[1])
    where = run.show(files[1])
    column = next((name for name in membership.SAMPLE_COLUMNS if name in columns), None)
    if column is None:
        return done("not checked", [failure(where, "no sample_id or sample column")])
    counts = Counter(row.get(column) or "" for row in rows)
    unknown = set(counts) - samples - {""}
    failures = [failure(where, f"{column} values that are not samples: {some(unknown)}")] if unknown else []
    unattributed = f"{counts['']} of no sample (inputs.viral_candidates, audit V50)"
    return done(f"{where}: {len(rows)} members, {unattributed}", failures)


def check_amg_samples(run):
    tables = [path for path in run.module_tables("amg_evidence") if "positive_samples" in run.table(path)[0]]
    genes = run.external(run.parameter("result_summary", "extensions", "amg_genes"))
    if genes is not None and genes.is_file() and "positive_samples" in run.table(genes)[0]:
        tables.append(genes)
    if not tables:
        return not_applicable(
            "no AMG gene table with positive_samples: amg_evidence is not in this run, or its table "
            "predates 2026-11-20 (audit V44)"
        )
    samples, reason = samples_or_reason(run)
    if samples is None:
        return reason
    failures = []
    for path in tables:
        cells = run.table(path)[1]["positive_samples"]
        names = {name.strip() for cell in cells for name in cell.split(";")} - {""}
        if names - samples:
            reason = f"positive_samples that are not samples of the run: {some(names - samples)}"
            failures.append(failure(run.show(path), reason))
    return done(f"{len(tables)} AMG gene tables against {len(samples)} samples", failures)


# Contract 3: abundance set and its source


def check_summary_set(run):
    summary = run.summary
    if summary is None:
        return not_applicable(NO_SUMMARY)
    if summary.problems:
        return done("not checked", summary.problems)
    status = summary.status
    absent = [key for key in ("abundance", "abundance_origin", "abundance_policy") if key not in status]
    if absent:
        reason = (
            f"records no {', '.join(absent)}: a result_summary of a release before 2026-11-20 (audit V48), "
            "whose abundance set cannot be confirmed"
        )
        return done("not checked", [failure(SUMMARY_STATUS, reason)])
    found = Counter(row.get("source") for row in summary.sources)
    problems = [f"no {name} row" for name in SUMMARY_MATRICES if not found[name]]
    problems += [f"{found[name]} {name} rows" for name in SUMMARY_MATRICES if found[name] > 1]
    if problems:
        return done("not checked", [failure(SOURCES, "; ".join(problems))])
    rows = {row["source"]: row for row in summary.sources if row["source"] in SUMMARY_MATRICES}
    joined, origin, policy = status["abundance"], status["abundance_origin"], status["abundance_policy"]
    detail = (
        f"abundance {joined}, abundance_origin {origin or '(none)'}, abundance_policy {policy or '(none)'}"
    )
    if joined == DISABLED:
        recorded = any(rows[name].get("state") != DISABLED or rows[name].get("path") for name in rows)
        if recorded or origin or policy:
            reason = "status.json says no abundance was joined, but a matrix, origin or policy is recorded"
            return done(detail, [failure(SOURCES, reason)])
        return done(detail, [])
    if joined != COMPLETED:
        return done(detail, [failure(SUMMARY_STATUS, f"abundance is {joined!r}, not completed or disabled")])
    failures = []
    states = {name: rows[name].get("state") for name in SUMMARY_MATRICES}
    if set(states.values()) != {COMPLETED}:
        failures.append(
            failure(SOURCES, "matrix rows not completed: " + some(f"{k} {v}" for k, v in states.items()))
        )
    origins = {name: rows[name].get("origin") or "(empty)" for name in SUMMARY_MATRICES}
    if set(origins.values()) != {origin}:
        listed = ", ".join(f"{name} {value}" for name, value in origins.items())
        reason = f"the four matrices are not one set: origins {listed}; status.json abundance_origin {origin}"
        failures.append(failure(SOURCES, reason))
    if any(not rows[name].get("path") for name in SUMMARY_MATRICES):
        failures.append(failure(SOURCES, "a completed matrix row names no path"))
        return done(detail, failures)
    located = {name: run.locate(rows[name]["path"]) for name in SUMMARY_MATRICES}
    if origin == THIS_RUN:
        failures += own_set(run, rows, located, policy)
    elif origin == IMPORTED:
        failures += imported_set(run, rows, located, policy)
    else:
        failures.append(failure(SUMMARY_STATUS, f"abundance_origin {origin!r} is not this_run or imported"))
    return done(detail, failures)


def own_set(run, rows, located, policy):
    """The run's own set: four files of one policy folder of results/viral_abundance/, whose status.json
    names the policy, which is the run's recorded default policy."""
    failures = []
    outside = [name for name, (_, inside) in located.items() if not inside]
    if outside:
        listed = ", ".join(f"{name} {rows[name]['path']}" for name in outside)
        failures.append(failure(SOURCES, f"origin this_run, but outside this run: {listed}"))
    folders = sorted({path.parent for path, inside in located.values() if inside})
    if len(folders) > 1:
        failures.append(
            failure(
                SOURCES, f"the four matrices lie in {len(folders)} folders: {some(map(run.show, folders))}"
            )
        )
    for folder in folders:
        record = read_json(folder / "status.json") or {}
        named = str(record.get("policy") or "").removeprefix(COVERM_PREFIX)
        if named != policy:
            reason = f"names policy {record.get('policy')!r}; result_summary's abundance_policy is {policy!r}"
            failures.append(failure(run.show(folder / "status.json"), reason))
    names = ABUNDANCE_FILES.get(policy) or {}
    wrong = [
        f"{name} {path.name}" for name, (path, _) in located.items() if names and path.name != names[name]
    ]
    if wrong:
        failures.append(failure(SOURCES, f"matrices under another metric's file name: {some(wrong)}"))
    try:
        default = recorded_default_policy(run.effective)
    except ValueError as exc:
        failures.append(failure(SUMMARY_STATUS, f"abundance_origin this_run, but {exc}"))
    else:
        if default != policy:
            reason = f"abundance_policy {policy}, but the run's viral_abundance.default_policy is {default}"
            failures.append(failure(SUMMARY_STATUS, reason))
    return failures


def imported_set(run, rows, located, policy):
    """An imported set: policy explicit, four files outside the run, those result_summary.imports names."""
    failures = []
    if policy != EXPLICIT_POLICY:
        reason = f"abundance_origin imported with abundance_policy {policy!r}; an imported set is 'explicit'"
        failures.append(failure(SUMMARY_STATUS, reason))
    inside = [name for name, (_, within) in located.items() if within]
    if inside:
        failures.append(failure(SOURCES, f"origin imported, but inside this run: {', '.join(inside)}"))
    imports = run.parameter("result_summary", "imports") or {}
    for name in SUMMARY_MATRICES:
        configured = run.external(imports.get(name))
        if configured is None:
            reason = f"{name} is imported, but the run's configuration sets no result_summary.imports.{name}"
            failures.append(failure(SOURCES, reason))
        elif Path(rows[name]["path"]) != configured:
            reason = f"{name} read {rows[name]['path']}, result_summary.imports.{name} is {configured}"
            failures.append(failure(SOURCES, reason))
    return failures


def check_summary_matrices(run):
    if run.summary is None:
        return not_applicable(NO_SUMMARY)
    located = run.summary_matrices()
    if len(located) != len(SUMMARY_MATRICES):
        return not_applicable("result_summary records no complete abundance set (see summary_abundance_set)")
    failures, shapes = [], {}
    for name, (path, _) in located.items():
        if not path.is_file():
            failures.append(failure(run.show(path), f"the {name} matrix result_summary joined is missing"))
            continue
        matrix = run.matrix(path)
        shapes[name] = (set(matrix.ids), matrix.header[1:], path)
    if "tpm" not in shapes:
        return done("not checked", failures)
    ids, columns, reference = shapes["tpm"]
    for name, (other_ids, other_columns, path) in shapes.items():
        if other_ids != ids:
            here, there = some(other_ids - ids) or "-", some(ids - other_ids) or "-"
            reason = f"vOTUs differ from {reference.name}: only here {here}; only there {there}"
            failures.append(failure(run.show(path), reason))
        if other_columns != columns:
            reason = f"sample columns {', '.join(other_columns)}; {reference.name} has {', '.join(columns)}"
            failures.append(failure(run.show(path), reason))
    return done(f"{len(ids)} vOTUs x {len(columns)} samples in each of the four matrices", failures)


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


# Contract 4: execution status


def check_status_records(run):
    records = sorted(path for path in run.module_tables("", "*.json") if is_status_name(path.name))
    if not records:
        return not_applicable("no status record under results/")
    failures, older = [], Counter()
    for path in records:
        where = run.show(path)
        try:
            record = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, ValueError) as exc:
            failures.append(failure(where, f"not readable as JSON: {exc}"))
            continue
        try:
            state = recorded_state(record)
        except ValueError as exc:
            reason = f"{exc}; a status record holds a public state word of lib/states.py or one it translates"
            failures.append(failure(where, reason))
            continue
        word = (
            record.get("state")
            if isinstance(record.get("state"), str) and record["state"]
            else record["status"]
        )
        if word not in PUBLIC:
            older[f"{word} -> {state}"] += 1
    detail = f"{len(records)} status records under results/"
    if older:
        detail += "; older words lib/states.py translates: " + ", ".join(
            f"{k} ({v})" for k, v in sorted(older.items())
        )
    return done(detail, failures)


def describe(words):
    text = f"not public state words: {some(repr(word) for word in words)}"
    older = sorted(word for word in words if word in LEGACY)
    if older:
        names = ", ".join(f"{word} for {LEGACY[word]}" for word in older)
        text += f" (older words: {names}; result_summary writes only public words since 2026-11-20, B5-D4)"
    return text


def check_summary_states(run):
    folder = run.results / "result_summary"
    if not folder.is_dir():
        if run.enabled("result_summary"):
            return done("not checked", [failure("results/result_summary", "missing")])
        return not_applicable(NO_SUMMARY)
    metadata = run.samples.columns  # the samples table's columns, which a summary table may carry
    failures, columns, records = [], 0, 0
    # abundance.tsv has no state column: past its own seven, its columns are the samples table's
    for path in [path for path in run.module_tables("result_summary") if path != folder / "abundance.tsv"]:
        names, values = run.table(path)
        for column in names:
            if is_state_column(column) and column not in NOT_RESULT_STATES and column not in metadata:
                columns += 1
                if values[column] - PUBLIC:
                    failures.append(failure(run.show(path), f"{column}: {describe(values[column] - PUBLIC)}"))
    for path in [folder / "status.json", *sorted((folder / "extensions").glob("*_status.json"))]:
        if not path.is_file():
            continue
        record = read_json(path)
        if record is None:
            failures.append(failure(run.show(path), "not a JSON object"))
            continue
        records += 1
        words = {key: record[key] for key in SUMMARY_STATUS_KEYS if key in record}
        if isinstance(record.get("source_states"), dict):
            words |= {f"source_states.{key}": value for key, value in record["source_states"].items()}
        wrong = {
            key: value for key, value in words.items() if not isinstance(value, str) or value not in PUBLIC
        }
        for key, value in sorted(wrong.items()):
            failures.append(failure(run.show(path), f"{key}: {describe({str(value)})}"))
    return done(f"{columns} state columns and {records} status records of result_summary", failures)


CHECKS = (
    ("identity", "representatives_unique", check_representatives),
    ("identity", "votu_ids_known", check_votu_ids),
    ("identity", "membership_rules", check_membership),
    ("identity", "region_coordinates", check_regions),
    ("samples", "matrix_sample_columns", check_matrix_samples),
    ("samples", "member_samples", check_member_samples),
    ("samples", "amg_positive_samples", check_amg_samples),
    ("abundance_set", "summary_abundance_set", check_summary_set),
    ("abundance_set", "summary_matrices_one_shape", check_summary_matrices),
    ("abundance_set", "default_policy_copies", check_default_copies),
    ("abundance_set", "tpm_column_sums", check_tpm_sums),
    ("execution_status", "status_records", check_status_records),
    ("execution_status", "summary_state_words", check_summary_states),
)


def check_receipted_products(run, *, additional=()):
    if (run.attempt or {}).get("state") != "succeeded":
        return done(
            "completed-product integrity", [failure("provenance/attempts", "latest attempt must succeed")]
        )
    required = set(additional)
    if run.enabled("viral_catalog"):
        required.update(
            f"results/viral_catalog/{name}"
            for name in (
                "representatives.fna",
                "members.tsv",
                "clusters.tsv",
                "membership.tsv",
                "status.json",
            )
        )
    if run.enabled("result_summary"):
        required.update(
            f"results/result_summary/{name}"
            for name in (
                "annotation.tsv",
                "abundance.tsv",
                "sources.tsv",
                "status.json",
                "lifestyle_by_sample.tsv",
                "lifestyle_summary.tsv",
                "host_coupling.tsv",
                "host_coupling_aggregates.tsv",
            )
        )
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
