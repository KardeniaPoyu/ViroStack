#!/usr/bin/env python3
"""Read-only acceptance report and evidence DRAFT for a finished run; stage acceptance records.

    python scripts/acceptance.py --run RUN [--output FILE.md] [--json FILE.json]
    python scripts/acceptance.py --run RUN --evidence-row MODULE
    python scripts/acceptance.py --run RUN --stage NAME [--note TEXT] [--dry-run] [--json FILE.json]

Reads the run's own records (latest attempt's effective configuration, module states, products
receipt, result tables) and checks invariants of the enabled modules. Each check is PASS, FAIL or
SKIP with a reason. Nothing is written inside RUN; the report goes to stdout unless --output is
given. Exit code 0 when no check failed, 1 otherwise, 2 when RUN is not a run directory.

The "Evidence draft" section collects what docs/development/evidence.md asks a promotion to
record. It is a draft for a person to complete; this script never edits evidence.md.

--stage NAME accepts a stage between pieces of a staged run (control/stage_acceptance.py): every
enabled module of NAME and of the earlier stages must have finished (accepted status.json states,
declared outputs present and recorded as completed products). Then it writes the one file it ever
writes inside a run, RUN/stages/NAME.accepted.json, which no rule reads, so nothing reruns. Refusals
carry an STG code: exit 1 when the stage is not complete, 2 for the others (running or interrupted,
accepted before, no stage targets recorded). --dry-run checks and prints the record without writing.
"""

import argparse
import csv
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from control.config import BREADTH_POLICY, MODULES, reuses_abundance, run_abundance  # noqa: E402
from control.errors import render_error  # noqa: E402
from control.identity import IdentityError, file_hash, identify_path  # noqa: E402
from control.stage_acceptance import ACCEPTED_STATES, NO_STATUS, accept_stage, file_entry  # noqa: E402
from control.stages import load_stages  # noqa: E402
from control.status import (  # noqa: E402
    effective_config,
    inspect_guard,
    list_attempts,
    module_states,
    read_json,
    recorded_state,
    recorded_samples,
    selected_modules,
)
from functional_summary.summarize import status_row  # noqa: E402
from lib.states import COMPLETED, EMPTY_CANDIDATES  # noqa: E402
from summary.source_branches import is_host_prediction  # noqa: E402

SCHEMA = "virostack.acceptance/1"
PASS, FAIL, SKIP = "PASS", "FAIL", "SKIP"
SCORE = re.compile(r"\(([^()]*)\)\s*$")
EXAMPLES = 5


def rows_of(path):
    with Path(path).open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return list(reader), list(reader.fieldnames or [])


def fasta_ids(path):
    with Path(path).open(encoding="utf-8") as handle:
        return [line[1:].split()[0] for line in handle if line.startswith(">") and line[1:].strip()]


def number(text):
    try:
        return float(text)
    except (TypeError, ValueError):
        return None


def result(check, module, state, detail, examples=()):
    examples = list(examples)
    item = {"check": check, "module": module, "state": state, "detail": detail}
    if examples:
        item["examples"] = examples[:EXAMPLES]
        item["count"] = len(examples)
    return item


def inside(run, path):
    path = Path(path).resolve()
    return path == run or run in path.parents


def shown(run, path):
    """A path in the run relative to it; a reused product of another run as it is."""
    path = Path(path)
    return str(path.relative_to(run.run)) if inside(run.run, path) else str(path)


class Run:
    def __init__(self, run):
        self.run = Path(run).resolve()
        attempts = list_attempts(self.run, inspect_guard(self.run))
        self.attempt = attempts[-1] if attempts else None
        self.effective = effective_config(self.run, self.attempt) or {}
        self.modules = selected_modules(self.run, self.attempt)
        self.states = module_states(self.run, self.modules)
        self.record = read_json(self.run / "provenance/run.json") or {}
        self.identity = self.record.get("scientific_identity") or {}
        self.products = read_json(self.run / "provenance/products.json") or {}
        self.results = self.run / "results"

    def enabled(self, name):
        return name in self.modules

    def abundance(self, metric):
        """(policy, path) of the run's default-policy matrix (its recorded configuration; breadth_filtered
        when it names none, B4-D5), the one its consumers read: the source run's when this run was made by
        `extend --from-run` with viral_abundance reused. ValueError with the reason when there is no
        recorded configuration or viral_abundance is neither enabled nor reused in it."""
        return run_abundance(self.effective, self.run, metric)

    def has_abundance(self):
        """viral_abundance ran in this run or was reused from another one (`extend --from-run`)."""
        return self.enabled("viral_abundance") or reuses_abundance(self.effective)

    def catalog_path(self):
        if self.enabled("viral_catalog"):
            return self.results / "viral_catalog/representatives.fna"
        value = (self.effective.get("inputs") or {}).get("viral_catalog")
        return Path(value) if value else None

    def catalog(self):
        """(vOTU ids, None) or (None, why they cannot be read)."""
        path = self.catalog_path()
        if path is None:
            return None, "no catalog: viral_catalog is not enabled and inputs.viral_catalog is not set"
        if not path.is_file():
            return None, f"catalog not found: {path}"
        return fasta_ids(path), None

    def samples(self):
        try:
            return sorted(recorded_samples(self.effective))
        except (OSError, KeyError, csv.Error):
            return []


def checked_output(run, path, entry=None):
    """Verify a published file with its receipt, or an in-run file outside results/."""
    relative = path.relative_to(run.run)
    covered = relative.parts[0] == "results"
    if covered and entry is None:
        files = run.products.get("files") or {}
        entry = files.get(relative.as_posix(), files.get(str(relative)))
    if entry is not None and not isinstance(entry, dict):
        raise ValueError(f"{relative}: malformed file receipt")
    checked, problems = file_entry(run.run, relative.as_posix(), entry, covered)
    if problems:
        raise ValueError(problems[0])
    return checked


def functional_evidence(run):
    root = run.results / "functional_annotation"
    manifest = root / "files.json"
    checked_output(run, manifest)
    record = read_json(manifest)
    if (
        recorded_state(record) != COMPLETED
        or not isinstance(record.get("files"), list)
        or not record["files"]
    ):
        raise ValueError("functional delivery has no completed file list")
    delivered = set()
    for entry in record["files"]:
        if not isinstance(entry, dict) or not isinstance(entry.get("path"), str):
            raise ValueError("functional delivery has a malformed file entry")
        path = Path(entry["path"])
        relative = path.relative_to(root)
        if relative in delivered:
            raise ValueError(f"duplicate functional output: {relative}")
        checked_output(run, path, entry)
        delivered.add(relative)
    params = run.effective["modules"]["functional_annotation"]["parameters"]
    states = []
    required = set()
    for kind, key, suffix in (("diamond", "diamond_databases", ".tsv"), ("hmm", "hmm_profiles", ".tbl")):
        for panel in params.get(key, []):
            status = Path(kind) / f"{panel}.status.tsv"
            if status not in delivered:
                raise ValueError(f"missing status for configured panel {panel}")
            states.append(status_row(root / status, panel)["status"])
            required.add(Path(kind) / f"{panel}{suffix}")
    if params.get("amrfinder"):
        required.update(Path("amrfinderplus") / name for name in ("hits.tsv", "summary.tsv"))
    if params.get("resfinder"):
        required.add(Path("resfinder/hits.tsv"))
    missing = required - delivered
    if missing:
        raise ValueError(f"missing configured functional output: {min(missing)}")
    only_empty_panels = states and set(states) == {"no_query_sequences"}
    other_searches = params.get("amrfinder") or params.get("resfinder")
    state = EMPTY_CANDIDATES if only_empty_panels and not other_searches else COMPLETED
    return state, f"verified functional delivery and {len(states)} configured panel status record(s)"


def host_evidence(run):
    params = run.effective["modules"]["host_prediction"]["parameters"]
    modes = ("prediction", "custom_prediction") if params.get("mode") == "both" else ("prediction",)
    states = set()
    tables = {f"Host_prediction_to_{rank}_m90.tsv" for rank in ("genus", "genome")}
    for mode in modes:
        root = run.results / "host_prediction" / mode
        receipt = root / "predictions.json"
        checked_output(run, receipt)
        record = read_json(receipt) or {}
        state = record.get("status")
        files = record.get("files")
        if state == "no_viral_sequences" and files == []:
            states.add(EMPTY_CANDIDATES)
            continue
        if state != COMPLETED or not isinstance(files, list) or len(files) != len(tables):
            raise ValueError(f"{mode}: invalid iPHoP prediction receipt")
        found = set()
        for entry in files:
            if not isinstance(entry, dict) or not isinstance(entry.get("path"), str):
                raise ValueError(f"{mode}: malformed iPHoP table receipt")
            path = Path(entry["path"])
            if path.parent != root / "native" or path.name not in tables or path.name in found:
                raise ValueError(f"{mode}: unexpected iPHoP prediction table")
            checked = checked_output(run, path)
            if not checked["bytes"] or checked["receipt_sha256"] != entry.get("sha256"):
                raise ValueError(f"{mode}: {path.name} differs from the iPHoP prediction receipt")
            found.add(path.name)
        states.add(COMPLETED)
    state = COMPLETED if COMPLETED in states else EMPTY_CANDIDATES
    return state, f"verified iPHoP evidence for {', '.join(modes)} ({', '.join(sorted(states))})"


def gene_sharing_evidence(run):
    root = run.results / "gene_sharing/summary"
    for name in (
        "query_assignments.tsv",
        "reference_assignments.tsv",
        "prediction_evidence.tsv",
        "summary.json",
    ):
        if not checked_output(run, root / name)["bytes"]:
            raise ValueError(f"empty vConTACT3 summary product: {name}")
    summary = read_json(root / "summary.json") or {}
    receipt = run.run / "work/gene_sharing/accepted/vcontact3_accepted.json"
    checked_output(run, receipt)
    record = read_json(receipt) or {}
    state = record.get("status")
    if state not in ("computed", "no_candidates") or summary.get("status") != state:
        raise ValueError("vConTACT3 completion receipt and summary have inconsistent or missing states")
    if summary.get("manifest_sha256") != file_hash(receipt):
        raise ValueError("vConTACT3 summary does not match its completion receipt")
    return (
        COMPLETED if state == "computed" else EMPTY_CANDIDATES,
        f"verified vConTACT3 receipt and summary ({state})",
    )


def report_evidence(run):
    if not checked_output(run, run.run / "report/index.html")["bytes"]:
        raise ValueError("report/index.html is empty")
    return NO_STATUS, "verified non-empty report/index.html (file only, no producer status)"


NATIVE_EVIDENCE = {
    "functional_annotation": functional_evidence,
    "gene_sharing": gene_sharing_evidence,
    "host_prediction": host_evidence,
    "report": report_evidence,
}


def check_module_states(run):
    if not run.modules:
        return [result("module_status", "run", SKIP, "no enabled modules recorded for this run")]
    state = (run.attempt or {}).get("state")
    ok = state == "succeeded"
    out = [result("attempt_succeeded", "run", PASS if ok else FAIL, f"latest attempt is {state}")]
    for name in run.modules:
        state = run.states.get(name, "unknown")
        if ok and state == "unknown" and name in NATIVE_EVIDENCE:
            try:
                recorded, detail = NATIVE_EVIDENCE[name](run)
            except (OSError, ValueError, KeyError, TypeError, csv.Error) as exc:
                out.append(result("module_status", name, FAIL, str(exc)))
            else:
                run.states[name] = recorded
                out.append(result("module_status", name, PASS, detail))
            continue
        # status.json uses the public result states (workflow/scripts/lib/states.py); a per-sample
        # module reports "mixed: a=1, b=2". Valid empty results pass and are named for the reader.
        words = set(re.findall(r"[a-z_]+(?==)", state)) if state.startswith("mixed:") else {state}
        bad = words - ACCEPTED_STATES
        note = "" if words == {COMPLETED} else " (includes a valid empty result; confirm it is expected)"
        detail = f"status is {state}" + ("" if bad else note)
        out.append(result("module_status", name, FAIL if bad else PASS, detail))
    return out


def annotation(run):
    path = run.results / "result_summary/annotation.tsv"
    if not run.enabled("result_summary"):
        return None, None, "result_summary is not enabled"
    if not path.is_file():
        return None, None, f"missing {path.relative_to(run.run)}"
    rows, fields = rows_of(path)
    return rows, fields, None


def check_annotation_rows(run):
    name = "annotation_one_row_per_votu"
    rows, fields, why = annotation(run)
    if rows is None:
        state = SKIP if not run.enabled("result_summary") else FAIL
        return [result(name, "result_summary", state, why)]
    catalog, why = run.catalog()
    if catalog is None:
        return [result(name, "result_summary", SKIP, why)]
    if "votu" not in fields:
        return [result(name, "result_summary", FAIL, "annotation.tsv has no votu column")]
    seen = [row["votu"] for row in rows]
    problems = [f"duplicate {v}" for v in sorted({v for v in seen if seen.count(v) > 1})]
    problems += [f"missing {v}" for v in sorted(set(catalog) - set(seen))]
    problems += [f"not in catalog {v}" for v in sorted(set(seen) - set(catalog))]
    detail = f"{len(rows)} rows, {len(set(catalog))} catalog vOTUs"
    return [result(name, "result_summary", FAIL if problems else PASS, detail, problems)]


def check_iphop(run):
    name = "iphop_best_score_is_max_candidate"
    rows, fields, why = annotation(run)
    if rows is None:
        return [result(name, "result_summary", SKIP, why)]
    needed = {"iphop_candidate_count", "iphop_confidence_score", "iphop_candidates"}
    if not needed <= set(fields):
        return [result(name, "result_summary", SKIP, "annotation.tsv has no iPHoP candidate columns")]
    bad, checked = [], 0
    for row in rows:
        count = number(row.get("iphop_candidate_count"))
        if count is None or count <= 1:
            continue
        checked += 1
        scores = []
        for part in row["iphop_candidates"].split(" | "):
            match = SCORE.search(part)
            scores.append(number(match.group(1)) if match else None)
        best = number(row["iphop_confidence_score"])
        if None in scores or best is None or len(scores) != int(count):
            bad.append(f"{row.get('votu')}: unreadable candidates or score ({row['iphop_candidates']})")
        elif best != max(scores):
            bad.append(f"{row.get('votu')}: iphop_confidence_score {best:g}, max candidate {max(scores):g}")
    if not checked:
        return [result(name, "result_summary", SKIP, "no row has more than one iPHoP candidate")]
    return [result(name, "result_summary", FAIL if bad else PASS, f"{checked} multi-candidate rows", bad)]


def check_imgvr(run):
    name = "imgvr_coverage_in_unit_interval"
    rows, fields, why = annotation(run)
    if rows is None:
        return [result(name, "result_summary", SKIP, why)]
    columns = [c for c in ("imgvr_qcov", "imgvr_scov") if c in fields]
    if not columns:
        return [result(name, "result_summary", SKIP, "annotation.tsv has no imgvr_qcov/imgvr_scov columns")]
    bad, checked = [], 0
    for row in rows:
        for column in columns:
            text = (row.get(column) or "").strip()
            if not text:
                continue
            checked += 1
            value = number(text)
            if value is None or not 0 <= value <= 1:
                bad.append(f"{row.get('votu')}: {column}={text}")
    if not checked:
        return [result(name, "result_summary", SKIP, "no IMG/VR coverage values present")]
    return [result(name, "result_summary", FAIL if bad else PASS, f"{checked} values", bad)]


def check_host_consensus(run):
    name = "host_consensus_is_a_prediction"
    path = run.results / "result_summary/extensions/host_consensus.tsv"
    if not run.enabled("result_summary"):
        return [result(name, "result_summary", SKIP, "result_summary is not enabled")]
    if not path.is_file():
        return [result(name, "result_summary", SKIP, f"no {path.relative_to(run.run)} in this run")]
    rows, fields = rows_of(path)
    if "candidate_host_consensus" not in fields:
        return [result(name, "result_summary", FAIL, "host_consensus.tsv has no candidate_host_consensus")]
    # An empty consensus means "sources disagree or none"; any other value must be a real prediction.
    bad = [
        f"{row.get('votu')}: {row['candidate_host_consensus']!r}"
        for row in rows
        if row["candidate_host_consensus"] and not is_host_prediction(row["candidate_host_consensus"])
    ]
    resolved = sum(1 for row in rows if row["candidate_host_consensus"])
    detail = f"{len(rows)} rows, {resolved} with a consensus"
    return [result(name, "result_summary", FAIL if bad else PASS, detail, bad)]


def abundance_tables(run):
    """([(module, path, vOTU set, sample set)] for the abundance tables this run has, [SKIP results]).

    The viral_abundance matrix is the TPM of the run's own default policy, from that policy's folder
    (coverm_primary/ for runs of the current default, breadth_filtered/ for runs configured that way,
    the unprefixed names for breadth_filtered runs of releases before B4-D5); the source run's when this
    run reused viral_abundance (`extend --from-run`)."""
    found, skipped = [], []
    long_table = run.results / "result_summary/abundance.tsv"
    if run.enabled("result_summary") and long_table.is_file():
        rows, fields = rows_of(long_table)
        key = "sample" if "sample" in fields else "sample_id"
        found.append(("result_summary", long_table, {r["votu"] for r in rows}, {r[key] for r in rows}))
    if run.has_abundance():
        try:
            _, matrix = run.abundance("tpm")
        except ValueError as exc:
            skipped.append(result("abundance_votus_and_samples", "viral_abundance", SKIP, str(exc)))
            matrix = None
        if matrix is not None and matrix.is_file():
            rows, fields = rows_of(matrix)
            found.append(("viral_abundance", matrix, {r[fields[0]] for r in rows}, set(fields[1:])))
    return found, skipped


def check_abundance(run):
    name = "abundance_votus_and_samples"
    tables, skipped = abundance_tables(run)
    if not tables:
        return skipped or [
            result(name, "viral_abundance", SKIP, "no abundance.tsv or default-policy votu_tpm.tsv")
        ]
    catalog, why = run.catalog()
    samples = set(run.samples())
    out = list(skipped)
    for module, path, votus, columns in tables:
        relative = shown(run, path)
        problems, notes = [], []
        if catalog is None:
            notes.append(f"vOTU subset not checked ({why})")
        else:
            problems += [f"vOTU not in catalog: {v}" for v in sorted(votus - set(catalog))]
        if not samples:
            notes.append("samples not checked (the recorded sample table is not readable)")
        else:
            problems += [f"sample without abundance: {s}" for s in sorted(samples - columns)]
            problems += [f"sample not in the run: {s}" for s in sorted(columns - samples)]
        detail = f"{relative}: {len(votus)} vOTUs, {len(columns)} samples"
        if notes:
            detail += "; " + "; ".join(notes)
        state = FAIL if problems else (SKIP if len(notes) == 2 else PASS)
        out.append(result(name, module, state, detail, problems))
    return out


def check_external_inputs(run):
    name = "external_inputs_match_recorded_sha256"
    out = []
    reuse = run.effective.get("reuse")
    for entry in (reuse.get("entries") if isinstance(reuse, dict) else None) or []:
        path = Path(str(entry.get("path")))
        if not path.is_file():
            out.append(result(name, "inputs", FAIL, f"reused file is missing: {path}"))
            continue
        same = file_hash(path) == entry.get("sha256")
        text = "matches" if same else "differs"
        out.append(result(name, "inputs", PASS if same else FAIL, f"reused {path}: sha256 {text}"))
    recorded = set(run.identity.get("input_contents") or [])
    for role, value in sorted((run.effective.get("inputs") or {}).items()):
        if not value or not isinstance(value, str):
            continue
        if not recorded:
            out.append(result(name, "inputs", SKIP, f"inputs.{role}: no content identity recorded"))
            continue
        try:
            content = identify_path(value)["content_identity"]
        except (IdentityError, OSError) as exc:
            out.append(result(name, "inputs", FAIL, f"inputs.{role}: {exc}"))
            continue
        same = content in recorded
        text = "matches the recorded content" if same else "content differs from what the run recorded"
        out.append(result(name, "inputs", PASS if same else FAIL, f"inputs.{role} {value}: {text}"))
    return out or [result(name, "inputs", SKIP, "the run has no imported external inputs")]


def module_table(run, module, relative):
    """(rows, fields, None) or (None, None, (state, why)) for a table of an enabled module."""
    if not run.enabled(module):
        return None, None, (SKIP, f"{module} is not enabled")
    path = run.results / module / relative
    if not path.is_file():
        return None, None, (FAIL, f"missing {path.relative_to(run.run)}")
    rows, fields = rows_of(path)
    return rows, fields, None


def check_catalog_quality(run):
    name, module = "catalog_quality_rows_and_completeness", "catalog_quality"
    rows, fields, why = module_table(run, module, "quality_summary.tsv")
    if rows is None:
        return [result(name, module, *why)]
    key = "contig_id" if "contig_id" in fields else fields[0] if fields else None
    if key is None or "completeness" not in fields:
        return [result(name, module, FAIL, "quality_summary.tsv has no contig_id or completeness column")]
    seen = [row[key] for row in rows]
    problems = [f"duplicate {v}" for v in sorted({v for v in seen if seen.count(v) > 1})]
    catalog, why = run.catalog()
    note = ""
    if catalog is None:
        note = f"; rows not compared with the catalog ({why})"
    else:
        problems += [f"missing {v}" for v in sorted(set(catalog) - set(seen))]
        problems += [f"not in catalog {v}" for v in sorted(set(seen) - set(catalog))]
    for row in rows:
        text = (row.get("completeness") or "").strip()
        if text and text.upper() != "NA":
            value = number(text)
            if value is None or not 0 <= value <= 100:
                problems.append(f"{row[key]}: completeness={text}")
    return [result(name, module, FAIL if problems else PASS, f"{len(rows)} rows{note}", problems)]


def check_diversity(run):
    module, out = "viral_diversity", []
    name = "alpha_one_row_per_sample"
    rows, fields, why = module_table(run, module, "alpha.tsv")
    samples = run.samples()
    if rows is None:
        out.append(result(name, module, *why))
    elif "sample" not in fields:
        out.append(result(name, module, FAIL, "alpha.tsv has no sample column"))
    elif not samples:
        out.append(result(name, module, SKIP, "the recorded sample table is not readable"))
    else:
        seen = [row["sample"] for row in rows]
        problems = [f"duplicate {v}" for v in sorted({v for v in seen if seen.count(v) > 1})]
        problems += [f"missing {v}" for v in sorted(set(samples) - set(seen))]
        problems += [f"not in the run {v}" for v in sorted(set(seen) - set(samples))]
        detail = f"{len(rows)} rows, {len(samples)} samples"
        out.append(result(name, module, FAIL if problems else PASS, detail, problems))
    name = "bray_curtis_is_a_distance_matrix"
    rows, fields, why = module_table(run, module, "bray_curtis.tsv")
    if rows is None:
        return out + [result(name, module, *why)]
    if not fields:
        return out + [result(name, module, FAIL, "bray_curtis.tsv is empty")]
    columns = fields[1:]
    labels = [row[fields[0]] for row in rows]
    problems = []
    if sorted(labels) != sorted(columns) or len(set(labels)) != len(labels):
        problems.append(f"not square: {len(labels)} row labels, {len(columns)} columns")
    if samples:
        problems += [f"not a sample of the run: {v}" for v in sorted(set(labels) - set(samples))]
    cells = {(row[fields[0]], c): (row.get(c) or "").strip() for row in rows for c in columns}
    for (a, b), text in sorted(cells.items()):
        if not text:  # a sample without abundance has no distance
            continue
        value = number(text)
        if value is None or not -1e-9 <= value <= 1 + 1e-9:
            problems.append(f"{a},{b}: {text} is outside [0,1]")
        elif a == b and abs(value) > 1e-9:
            problems.append(f"{a},{a}: diagonal is {text}")
        elif a < b and cells.get((b, a)):
            other = number(cells[(b, a)])
            if other is None or abs(other - value) > 1e-9:
                problems.append(f"{a},{b}: {text} but {b},{a}: {cells[(b, a)]}")
    detail = f"{len(labels)} x {len(columns)}"
    return out + [result(name, module, FAIL if problems else PASS, detail, problems)]


def matrix(path):
    rows, fields = rows_of(path)
    return {row[fields[0]]: {c: number(row.get(c)) for c in fields[1:]} for row in rows}, fields[1:]


def check_tpm(run):
    """TPM sums and zero counts of the run's default-policy matrices.

    breadth_filtered renormalises TPM over the retained vOTU-sample pairs, so each sample sums to 1e6
    (0 without any). A CoverM policy takes CoverM's TPM over all vOTUs and sets it to 0 below the
    breadth rule without renormalising (risk R14), so a sample sums to at most 1e6: checked are no
    negative value and no sum above 1e6. In both, a zero count must have zero TPM and RPKM."""
    name, module = "tpm_sums_and_zero_counts", "viral_abundance"
    if not run.has_abundance():
        return [result(name, module, SKIP, f"{module} is not enabled")]
    try:
        policy, tpm_path = run.abundance("tpm")
        _, counts_path = run.abundance("counts")
        _, rpkm_path = run.abundance("rpkm")
    except ValueError as exc:
        return [result(name, module, SKIP, f"default abundance policy unknown: {exc}")]
    if not tpm_path.is_file():
        return [result(name, module, FAIL, f"missing {shown(run, tpm_path)}")]
    tpm, samples = matrix(tpm_path)
    renormalised = policy == BREADTH_POLICY
    problems = []
    for sample in samples:
        values = [row[sample] for row in tpm.values()]
        if None in values:
            problems.append(f"{sample}: unreadable TPM value")
            continue
        total = sum(values)
        if renormalised and abs(total - 1e6) > 1 and abs(total) > 1e-9:
            problems.append(f"{sample}: TPM sums to {total:.10g}, expected 1e6 or 0")
        if not renormalised and (total > 1e6 + 1 or min(values, default=0) < 0):
            problems.append(f"{sample}: TPM sums to {total:.10g}, expected 0 to 1e6 with no negative value")
    note = f"; zero counts not checked (no {counts_path.name})"
    if counts_path.is_file():
        note = ""
        counts, _ = matrix(counts_path)
        others = {"TPM": tpm}
        if rpkm_path.is_file():
            others["RPKM"] = matrix(rpkm_path)[0]
        for votu, row in sorted(counts.items()):
            for sample, count in sorted(row.items()):
                if count != 0:
                    continue
                for label, table in others.items():
                    value = table.get(votu, {}).get(sample)
                    if value:
                        problems.append(f"{votu} in {sample}: count 0 but {label} {value:g}")
    rule = "each sample 1e6 or 0" if renormalised else "each sample at most 1e6, not renormalised (R14)"
    detail = (
        f"{shown(run, tpm_path)} (policy {policy}; {rule}): {len(tpm)} vOTUs, {len(samples)} samples{note}"
    )
    return [result(name, module, FAIL if problems else PASS, detail, problems)]


AMG_TIERS = {"high_confidence", "review", "not_supported"}


def check_amg(run):
    name, module = "amg_genes_in_catalog_with_known_tier", "amg_evidence"
    rows, fields, why = module_table(run, module, "genes.tsv")
    if rows is None:
        return [result(name, module, *why)]
    if not {"scaffold", "evidence_tier"} <= set(fields):
        return [result(name, module, FAIL, "genes.tsv has no scaffold or evidence_tier column")]
    problems = [
        f"{row['scaffold']}: evidence_tier {row['evidence_tier']!r}"
        for row in rows
        if row["evidence_tier"] not in AMG_TIERS
    ]
    catalog, why = run.catalog()
    note = ""
    if catalog is None:
        note = f"; vOTUs not compared with the catalog ({why})"
    else:
        problems += [
            f"vOTU not in catalog: {v}" for v in sorted({r["scaffold"] for r in rows} - set(catalog))
        ]
    return [result(name, module, FAIL if problems else PASS, f"{len(rows)} genes{note}", problems)]


CHECKS = [
    check_module_states,
    check_annotation_rows,
    check_iphop,
    check_imgvr,
    check_host_consensus,
    check_abundance,
    check_external_inputs,
    check_catalog_quality,
    check_diversity,
    check_tpm,
    check_amg,
]


def tool_versions(run, module):
    """["megahit 1.2.9", ...] for the tools the module ran, from the run's environment records."""
    environments = run.identity.get("environments") or {}
    versions = {}
    for record in environments.values():
        if not isinstance(record, dict):
            continue
        for package in (record.get("conda") or []) + (record.get("python_distributions") or []):
            if isinstance(package, dict) and package.get("name"):
                versions.setdefault(str(package["name"]).lower(), package.get("version"))
    try:
        from control.methods import module_tools

        settings = (run.effective.get("modules") or {}).get(module, {}).get("parameters") or {}
        tools = module_tools(module, settings, run.effective)
    except Exception as exc:  # noqa: BLE001 - a draft line, never a reason to fail the report
        return [f"(tool list unavailable: {type(exc).__name__}: {exc})"]
    return [f"{tool} {versions.get(tool.lower()) or '(version not recorded)'}" for tool in tools]


def benchmarks(run, module):
    """[(rule file, jobs, total seconds, max RSS MB)] from RUN/logs/MODULE/**/*.benchmark.tsv."""
    grouped = {}
    for path in sorted((run.run / "logs" / module).rglob("*.benchmark.tsv")):
        try:
            rows, _ = rows_of(path)
        except (OSError, csv.Error, UnicodeDecodeError):
            continue
        entry = grouped.setdefault(path.name.removesuffix(".benchmark.tsv"), [0, 0.0, 0.0])
        for row in rows:
            entry[0] += 1
            entry[1] += number(row.get("s")) or 0.0
            entry[2] = max(entry[2], number(row.get("max_rss")) or 0.0)
    return [(name, *values) for name, values in sorted(grouped.items())]


def result_counts(run, module):
    directory = run.results / module
    prefix = f"results/{module}/"
    recorded = sum(1 for key in run.products.get("files") or {} if key.startswith(prefix))
    tables = []
    for path in sorted(directory.glob("*.tsv")) if directory.is_dir() else []:
        with path.open(encoding="utf-8", errors="replace") as handle:
            tables.append((path.name, max(sum(1 for _ in handle) - 1, 0)))
    return recorded, tables


def evidence_draft(run):
    catalog, _ = run.catalog()
    databases = run.identity.get("databases") or {}
    draft = {}
    for module in run.modules:
        recorded, tables = result_counts(run, module)
        draft[module] = {
            "status": run.states.get(module, "unknown"),
            "tools": tool_versions(run, module),
            "samples": len(run.samples()),
            "votus": len(set(catalog)) if catalog is not None else None,
            "benchmarks": [
                {"rule": n, "jobs": j, "seconds": round(s, 1), "max_rss_mb": round(r, 1)}
                for n, j, s, r in benchmarks(run, module)
            ],
            "recorded_files": recorded,
            "tables": [{"file": name, "rows": count} for name, count in tables],
        }
    return {
        "run_identity": run.record.get("identity"),
        "release": (run.attempt or {}).get("release"),
        "databases": {
            name: {"version": item.get("version"), "content_identity": item.get("content_identity")}
            for name, item in sorted(databases.items())
            if isinstance(item, dict)
        },
        "modules": draft,
    }


def build_report(run_dir):
    run = Run(run_dir)
    checks = [item for check in CHECKS for item in check(run)]
    counts = {state: sum(1 for item in checks if item["state"] == state) for state in (PASS, FAIL, SKIP)}
    return {
        "schema": SCHEMA,
        "run": str(run.run),
        "attempt": (run.attempt or {}).get("attempt"),
        "attempt_state": (run.attempt or {}).get("state"),
        "modules": run.states,
        "checks": checks,
        "summary": counts,
        "evidence_draft": evidence_draft(run),
    }


def evidence_row(report, module):
    """One DRAFT row for the "By module" table of docs/development/evidence.md, or None."""
    draft = report["evidence_draft"]
    item = draft["modules"].get(module)
    if item is None:
        return None
    checks = [c for c in report["checks"] if c["module"] == module]
    counts = ", ".join(f"{sum(1 for c in checks if c['state'] == s)} {s}" for s in (PASS, FAIL, SKIP))
    votus = "unknown" if item["votus"] is None else item["votus"]
    record = (
        f"DRAFT from run `{Path(report['run']).name}` (identity {str(draft['run_identity'] or '?')[:12]}, "
        f"release {draft['release'] or '?'}): status {item['status']}; "
        f"tools {', '.join(item['tools']) or 'none listed'}; {item['samples']} samples, {votus} catalog vOTUs; "
        f"{item['recorded_files']} files in the products receipt; acceptance checks {counts}"
    )
    cells = [module, "L? (to decide)", record, "... (to decide)", "... (to decide)"]
    return "| " + " | ".join(str(cell).replace("|", "/") for cell in cells) + " |"


def render(report):
    counts = report["summary"]
    lines = [
        f"# Acceptance report: {Path(report['run']).name}",
        "",
        f"Run: `{report['run']}`  ",
        f"Latest attempt: {report['attempt']} ({report['attempt_state']})  ",
        f"Checks: {counts[PASS]} PASS, {counts[FAIL]} FAIL, {counts[SKIP]} SKIP",
        "",
        "These checks test invariants of the result tables. PASS is not scientific acceptance.",
        "",
        "## Checks",
        "",
        "| Result | Module | Check | Detail |",
        "|---|---|---|---|",
    ]
    for item in report["checks"]:
        detail = item["detail"].replace("|", "\\|")
        lines.append(f"| {item['state']} | {item['module']} | {item['check']} | {detail} |")
    failed = [item for item in report["checks"] if item["state"] == FAIL and item.get("examples")]
    if failed:
        lines += ["", "### Failing rows", ""]
        for item in failed:
            more = item["count"] - len(item["examples"])
            lines.append(f"- {item['check']} ({item['module']}): {item['count']} problem(s)")
            lines += [f"  - {example}" for example in item["examples"]]
            if more > 0:
                lines.append(f"  - ... and {more} more")
    draft = report["evidence_draft"]
    lines += [
        "",
        "## Evidence draft (DRAFT, not a verification record)",
        "",
        "Collected from the run's own records for a person to complete and review before anything",
        "is copied into docs/development/evidence.md. This script does not edit that file.",
        "",
        f"- run identity: {draft['run_identity'] or '(not recorded)'}",
        f"- release: {draft['release'] or '(not recorded)'}",
    ]
    if draft["databases"]:
        for name, item in draft["databases"].items():
            lines.append(
                f"- database {name}: version {item['version'] or '?'}, "
                f"content {str(item['content_identity'] or '?')[:16]}"
            )
    else:
        lines.append("- databases: none recorded by the run")
    for module, item in draft["modules"].items():
        votus = "unknown" if item["votus"] is None else item["votus"]
        lines += [
            "",
            f"### {module} (DRAFT)",
            "",
            f"- status: {item['status']}",
            f"- tool versions: {', '.join(item['tools']) or '(none listed for this module)'}",
            f"- input size: {item['samples']} samples, {votus} catalog vOTUs",
            f"- result: {item['recorded_files']} files in the products receipt"
            + "".join(f"; {t['file']} {t['rows']} rows" for t in item["tables"]),
        ]
        if item["benchmarks"]:
            lines.append("- runtime per rule (benchmark files):")
            lines += [
                f"  - {b['rule']}: {b['jobs']} job(s), {b['seconds']} s total, max RSS {b['max_rss_mb']} MB"
                for b in item["benchmarks"]
            ]
        else:
            lines.append("- runtime per rule: no benchmark files under logs/" + module)
        lines.append("- remaining limits: ... (to be written by the person who reviewed the results)")
    return "\n".join(lines) + "\n"


def render_stage(record, path, written):
    lines = [
        f"Stage {record['stage']} (with {', '.join(record['stages'][:-1]) or 'no earlier stage'}): complete",
        f"Latest attempt: {record['attempt']['attempt']} ({record['attempt']['state']})",
        "Modules:",
    ]
    for name, item in record["modules"].items():
        outputs = f"{item['declared_outputs']} declared output(s)"
        lines.append(f"  {name} [{item['stage']}]: status {item['status']}, {outputs}")
    lines.append(f"Files checked: {len(record['files'])}")
    lines += [f"WARNING: {text}" for text in record.get("warnings", [])]
    if written:
        lines.append(f"Accepted: {path}")
    else:
        lines.append(f"Dry run: nothing written; the record would be {path}")
    lines.append(SCOPE_NOTE)
    return "\n".join(lines) + "\n"


SCOPE_NOTE = "This records workflow completeness, not scientific acceptance of the results."


def stage_main(run, args):
    """--stage: check the stage, then write its record unless --dry-run (exit 0, 1 incomplete, 2 refused)."""
    try:
        path, record = accept_stage(run, args.stage, note=args.note, write=not args.dry_run)
    except IdentityError as exc:
        for problem in getattr(exc, "problems", []):
            print(f"PROBLEM: {problem}", file=sys.stderr)
        print("\n".join(render_error(exc, run=run)), file=sys.stderr)
        return 1 if exc.code == "STG002" else 2
    sys.stdout.write(render_stage(record, path, written=not args.dry_run))
    if args.json:
        args.json.write_text(json.dumps(record, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return 0


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument(
        "--run", required=True, type=Path, help="run directory (only read, except the --stage record)"
    )
    parser.add_argument("--output", type=Path, help="write the Markdown report here instead of stdout")
    parser.add_argument("--json", type=Path, help="also write the report as JSON")
    parser.add_argument(
        "--evidence-row",
        metavar="MODULE",
        help="print only one DRAFT row for the By module table of docs/development/evidence.md",
    )
    parser.add_argument(
        "--stage",
        metavar="NAME",
        choices=[name for name, _ in load_stages(ROOT, MODULES)],
        help="accept this stage (config/stages.yaml) and the earlier ones: check, then write "
        "RUN/stages/NAME.accepted.json, a record no rule reads",
    )
    parser.add_argument("--note", help="with --stage: what the person checked, kept in the record")
    parser.add_argument(
        "--dry-run", action="store_true", help="with --stage: check and print the record, write nothing"
    )
    args = parser.parse_args(argv)
    if args.stage is None and (args.note is not None or args.dry_run):
        parser.error("--note and --dry-run go with --stage")
    if args.stage is not None and (args.output or args.evidence_row):
        parser.error("--stage does not take --output or --evidence-row")
    run = args.run.resolve()
    if args.stage is None and not (run / "provenance").is_dir():
        print(f"ERROR IDN001: Not a run directory: {run}", file=sys.stderr)
        print("NEXT: pass the run.directory of a run", file=sys.stderr)
        return 2
    for target in (args.output, args.json):
        if target is not None and inside(run, target):
            print(
                f"ERROR: {target} is inside the run; acceptance never writes into a run except its "
                "--stage record.\n"
                "NEXT: choose a path outside RUN",
                file=sys.stderr,
            )
            return 2
    if args.stage is not None:
        return stage_main(run, args)
    report = build_report(run)
    if args.evidence_row:
        row = evidence_row(report, args.evidence_row)
        if row is None:
            print(f"ERROR: {args.evidence_row} is not an enabled module of this run", file=sys.stderr)
            print("NEXT: choose one of: " + ", ".join(report["evidence_draft"]["modules"]), file=sys.stderr)
            return 2
        text = row + "\n"
    else:
        text = render(report)
    if args.output:
        args.output.write_text(text, encoding="utf-8")
    else:
        sys.stdout.write(text)
    if args.json:
        args.json.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return 1 if report["summary"][FAIL] else 0


if __name__ == "__main__":
    raise SystemExit(main())
