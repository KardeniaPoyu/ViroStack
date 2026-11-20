"""MAG function evidence adapters used by the virus–MAG join."""

import re
from collections import defaultdict

from integration_io import read, text

# mag_annotation's mag_function.tsv types each row (audit V11): a KO is a `KEGG_KO` row (eggNOG-mapper's
# KEGG_ko column or a KOfam hit above its profile threshold); an eggNOG seed ortholog of a hit without a KO
# (`eggNOG_seed_ortholog`) and a panel subject (`subject_id`) are other annotations, never KOs.
KO_TYPE = "KEGG_KO"
KO = re.compile(r"K\d{5}")
# States of mag_function_status.tsv (workflow/scripts/integration/mag_deliver.py).
HIT_STATES = {"seed_ortholog_only", "ko_evidence", "similarity_hit"}
STATUS_STATES = HIT_STATES | {"not_run", "run_no_hit"}
FUNCTION_FIELDS = ["mag_id", "database", "annotation", "annotation_type"]
ANNOTATION_TYPES = {KO_TYPE, "eggNOG_seed_ortholog", "subject_id"}


def mag_functions(function, mags, *, typed=False):
    """MAG -> {kos, other, pairs}: distinct KO IDs, other (database, annotation) pairs, every typed row."""
    rows, fields = read(function, ["mag_id", "database", "annotation"])
    if "annotation_type" not in fields:
        raise ValueError(
            f"{function} has no annotation_type column: a MAG function table written before audit V11 "
            "holds eggNOG seed orthologs in `annotation`, which cannot be told from KOs; rerun "
            "mag_annotation (mag_function_long) or supply a table with annotation_type"
        )
    functions = {m: {"kos": set(), "other": set(), "pairs": set()} for m in mags}
    for r in rows:
        if r["mag_id"] not in mags:
            raise ValueError("Function row not in representative MAG set")
        kind = text(r["annotation_type"])
        if not kind:
            raise ValueError(f"Function row without annotation_type: {r['mag_id']} {r['annotation']}")
        if typed and kind not in ANNOTATION_TYPES:
            raise ValueError(f"Unknown annotation_type {kind!r} for MAG {r['mag_id']}")
        if typed and (not r["database"].strip() or not r["annotation"].strip()):
            raise ValueError(f"MAG {r['mag_id']} has a blank database or annotation")
        entry = functions[r["mag_id"]]
        if kind == KO_TYPE:
            if not KO.fullmatch(r["annotation"]):
                raise ValueError(f"KEGG_KO row with a non-KO annotation: {r['annotation']!r}")
            entry["kos"].add(r["annotation"])
        else:
            entry["other"].add((r["database"], r["annotation"]))
        entry["pairs"].add((r["database"], r["annotation"], kind))
    return functions


def validate_typed_status(states, status_rows, functions):
    """Each supplied status row must match the selected function table at MAG × database grain."""
    databases = {database for by_database in states.values() for database in by_database}
    for mag, by_database in states.items():
        if not by_database:
            raise ValueError("mag_function_status.tsv has no row for MAG " + mag)
        if by_database.keys() != databases:
            raise ValueError(f"Function status must name the same databases for each MAG: {mag}")
        kinds_by_database = defaultdict(set)
        kos_by_database = defaultdict(set)
        for database, annotation, kind in functions[mag]["pairs"]:
            kinds_by_database[database].add(kind)
            if kind == KO_TYPE:
                kos_by_database[database].add(annotation)
        missing = kinds_by_database.keys() - by_database.keys()
        if missing:
            raise ValueError(
                f"Function status missing for MAG {mag} database(s): {', '.join(sorted(missing))}"
            )
        for database, state in by_database.items():
            kinds = kinds_by_database[database]
            if KO_TYPE in kinds:
                allowed = {"ko_evidence"}
            elif kinds == {"eggNOG_seed_ortholog"}:
                allowed = {"seed_ortholog_only"}
            elif kinds == {"subject_id"}:
                allowed = {"similarity_hit"}
            elif kinds:
                allowed = set()
            else:
                allowed = {"not_run", "run_no_hit"}
            if state not in allowed:
                raise ValueError(f"Function table and status disagree for MAG {mag} database {database}")
            count = status_rows[mag, database].get("ko_count", "NA")
            if count not in ("", "NA") and (
                not count.isdecimal() or int(count) != len(kos_by_database[database])
            ):
                raise ValueError(f"Function status KO count disagrees for MAG {mag} database {database}")


def mag_function_states(path, mags, functions, *, typed=False):
    """MAG -> the states of mag_function_status.tsv, checked against the function table."""
    states = {m: {} for m in mags}
    status_rows = {}
    for r in read(path, ["mag_id", "database", "state"])[0]:
        if r["mag_id"] not in mags:
            raise ValueError("Function status row not in representative MAG set: " + r["mag_id"])
        if r["state"] not in STATUS_STATES or r["database"] in states[r["mag_id"]]:
            raise ValueError(f"Invalid or duplicate function status: {r['mag_id']} {r['database']}")
        if typed and not r["database"].strip():
            raise ValueError(f"MAG {r['mag_id']} has a blank database in the function status")
        states[r["mag_id"]][r["database"]] = r["state"]
        if typed:
            status_rows[r["mag_id"], r["database"]] = r
    if typed:
        validate_typed_status(states, status_rows, functions)
        return states
    for mag, by_database in states.items():
        if not by_database:
            raise ValueError("mag_function_status.tsv has no row for MAG " + mag)
        found = set(by_database.values())
        if bool(functions[mag]["kos"]) != ("ko_evidence" in found) or bool(functions[mag]["pairs"]) != bool(
            found & HIT_STATES
        ):
            raise ValueError(f"mag_function.tsv and mag_function_status.tsv disagree for MAG {mag}")
    return states


def function_status(entry, states):
    """KO evidence, seed ortholog or similarity only, or no annotation (run without a hit / not run)."""
    if entry["kos"]:
        return "ko_evidence"
    if entry["other"]:
        return "seed_ortholog_or_similarity_only"
    if states is None:
        return "no_annotations_or_not_assessed"
    return "run_no_hit" if set(states.values()) - {"not_run"} else "not_run"
