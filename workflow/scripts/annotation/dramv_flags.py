"""Re-derive two DRAM-v auxiliary flags that DRAM 1.4.6 cannot set.

DRAM 1.4.6 has two defects in its viral auxiliary flags:

* ``A`` (cell-entry CAZy): ``find_best_dbcan_hit`` keeps the ``.hmm`` suffix
  (``GH23.hmm``), so the family never intersects ``CELL_ENTRY_CAZYS`` and the
  flag never fires.
* ``T`` (transposon): ``is_transposon`` only matches bracketed PFAM
  descriptions. Without a description database the table holds bare
  accessions, so the flag is lost.

The correction adds a flag only when DRAM's own constants support it and never
removes one; M/K/E are not re-derived. DRAM is not re-run. The DRAM-written
value stays in ``amg_flags_native`` on every row. The step is idempotent and
changes nothing for a DRAM release that sets these flags itself, so it always
runs. ``pfam_description_form: bare`` in the status record warns that DRAM ran
without PFAM descriptions, which also weakens M/K/E and is not fixed here.

Ordinary ``DRAM-v.py annotate`` (no VirSorter2 affi input) writes no
``auxiliary_score`` column; this step never reads it, so the column is not
required, and the status records whether it is present (``auxiliary_score_column``).
When the viral_annotation producer recorded ``no_candidates`` (an empty catalog,
DRAM-v not run), ``--producer-status`` says so: the placeholder table must be
empty and the corrected table is header-only with ``EMPTY_FIELDS`` and the state
``empty_candidates``.
"""

from __future__ import annotations

import argparse
import re
import sys
from collections import Counter
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Mapping

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from lib.states import COMPLETED, EMPTY_CANDIDATES, NO_HITS, read_state, write_status  # noqa: E402
from lib.tables import read_tsv, write_tsv  # noqa: E402

NATIVE_FLAG_COLUMN = "amg_flags_native"
REQUIRED = ("scaffold", "amg_flags")
# Header of the corrected table when the catalog had no candidates: the columns that the
# DRAM-v consumers require (AMG evidence and context, contamination flags' default
# ribosomal columns, the result-summary AMG context), in DRAM-v's order.
EMPTY_FIELDS = (
    "",
    "scaffold",
    "gene_position",
    "start_position",
    "end_position",
    "strandedness",
    "rank",
    "kegg_hit",
    "pfam_hits",
    "cazy_best_hit",
    "is_transposon",
    "amg_flags",
    NATIVE_FLAG_COLUMN,
)
CONTEXT_VERIFIED = "exact_sequence_verified"
PFAM_ACCESSION = re.compile(r"PF\d{5}")
BRACKETED_PFAM = re.compile(r"\[PF\d{5}(?:\.\d+)?\]")
NO_FLAG = frozenset({"", "F", "nan"})


@dataclass(frozen=True)
class FlagCorrection:
    """Corrected rows plus the audit trail of what changed and what could not be checked."""

    rows: list[dict[str, str]]
    native_counts: Counter[str]
    corrected_counts: Counter[str]
    gained: list[dict[str, str]]
    checks: dict[str, str]


def cazy_family(best_hit: str) -> str:
    """Family name as DRAM should have compared it: no subfamily, no ``.hmm`` suffix."""
    if best_hit in NO_FLAG:
        return ""
    return best_hit.split("_")[0].removesuffix(".hmm")


def flag_set(value: str) -> set[str]:
    return set() if value in NO_FLAG else set(value)


def added_flags(
    row: Mapping[str, str],
    checks: dict[str, str],
    cell_entry: set[str],
    transposon: set[str],
) -> list[str]:
    """Flags DRAM should have set for this gene but did not."""
    present = flag_set(row["amg_flags"])
    gained = set()
    if checks["A"] == "rederived" and cazy_family(row["cazy_best_hit"]) in cell_entry:
        gained.add("A")
    if checks["T"] == "rederived" and set(PFAM_ACCESSION.findall(row["pfam_hits"])) & transposon:
        gained.add("T")
    return sorted(gained - present)


def correct_flags(
    rows: Iterable[Mapping[str, str]],
    fields: list[str],
    cell_entry: set[str],
    transposon: set[str],
) -> FlagCorrection:
    """Return new rows with corrected ``amg_flags``; the input rows are not modified."""
    if "amg_flags" not in fields:
        raise ValueError("DRAM-v annotations lack the amg_flags column")
    checks = {
        "A": "rederived" if "cazy_best_hit" in fields else "not_applicable_no_cazy_column",
        "T": "rederived" if "pfam_hits" in fields else "not_applicable_no_pfam_column",
    }
    native_counts: Counter[str] = Counter()
    corrected_counts: Counter[str] = Counter()
    corrected_rows: list[dict[str, str]] = []
    gained_rows: list[dict[str, str]] = []
    for row in rows:
        native = row.get(NATIVE_FLAG_COLUMN, row["amg_flags"])
        gained = added_flags(row, checks, cell_entry, transposon)
        current = row["amg_flags"]
        # Keep DRAM's own order and append, so unchanged rows stay byte-identical.
        corrected = current + "".join(gained) if current not in NO_FLAG else ("".join(gained) or current)
        native_counts.update(flag_set(native))
        corrected_counts.update(flag_set(corrected))
        corrected_rows.append({**row, "amg_flags": corrected, NATIVE_FLAG_COLUMN: native})
        if gained:
            gained_rows.append(
                {
                    "gene": row[fields[0]],
                    "scaffold": row.get("scaffold", ""),
                    "native_flags": native,
                    "gained_flags": "".join(gained),
                    "cazy_best_hit": row.get("cazy_best_hit", ""),
                    "pfam_hits": row.get("pfam_hits", ""),
                }
            )
    return FlagCorrection(corrected_rows, native_counts, corrected_counts, gained_rows, checks)


def delta_rows(result: FlagCorrection) -> list[dict[str, object]]:
    """One row per flag: DRAM count, corrected count and the number gained."""
    flags = sorted(set(result.native_counts) | set(result.corrected_counts))
    return [
        {
            "flag": flag,
            "native_count": result.native_counts[flag],
            "corrected_count": result.corrected_counts[flag],
            "gained": result.corrected_counts[flag] - result.native_counts[flag],
            "check": result.checks.get(flag, "unchanged_by_correction"),
        }
        for flag in flags
    ]


def pfam_description_form(rows: list[dict[str, str]], fields: list[str]) -> str:
    """``bracketed`` when DRAM had PFAM descriptions, ``bare`` when it had only accessions."""
    if "pfam_hits" not in fields:
        return "absent"
    values = [row["pfam_hits"] for row in rows if PFAM_ACCESSION.search(row["pfam_hits"])]
    if not values:
        return "absent"
    bracketed = sum(bool(BRACKETED_PFAM.search(value)) for value in values)
    if bracketed == len(values):
        return "bracketed"
    return "bare" if bracketed == 0 else "mixed"


def installed_constants() -> tuple[set[str], set[str], str]:
    """DRAM's own constants and version from the active DRAM-v environment (no transcription)."""
    from importlib.metadata import PackageNotFoundError, version

    from mag_annotator.annotate_vgfs import CELL_ENTRY_CAZYS, TRANSPOSON_PFAMS

    try:
        dram_version = version("DRAM-bio")
    except PackageNotFoundError:
        dram_version = "unknown"
    return set(CELL_ENTRY_CAZYS), set(TRANSPOSON_PFAMS), dram_version


DELTA_FIELDS = ["flag", "native_count", "corrected_count", "gained", "check"]
GAINED_FIELDS = ["gene", "scaffold", "native_flags", "gained_flags", "cazy_best_hit", "pfam_hits"]


def write_empty_candidates(native: Path, output: Path, audit: Path, producer_status: Path) -> None:
    """The producer saw an empty catalog and did not run DRAM-v: zero genes, stated as such."""
    _, rows = read_tsv(native)
    if rows:
        raise ValueError(f"{producer_status} records no_candidates but {native} has {len(rows)} rows")
    write_tsv(output, [], EMPTY_FIELDS)
    write_tsv(audit / "flag_delta.tsv", [], DELTA_FIELDS)
    write_tsv(audit / "gained_genes.tsv", [], GAINED_FIELDS)
    write_status(
        audit / "status.json",
        EMPTY_CANDIDATES,
        reason="the DRAM-v producer had no candidate sequences (empty catalog); DRAM-v was not run",
        genes=0,
        genes_gained=0,
        native_table=str(native),
        producer_status=str(producer_status),
    )


def run(native: Path, output: Path, audit: Path, producer_status: Path | None = None) -> None:
    if producer_status is not None and read_state(producer_status) == EMPTY_CANDIDATES:
        write_empty_candidates(native, output, audit, producer_status)
        return
    fields, rows = read_tsv(native, required=REQUIRED)
    cell_entry, transposon, dram_version = installed_constants()
    result = correct_flags(rows, fields, cell_entry, transposon)
    out_fields = fields if NATIVE_FLAG_COLUMN in fields else [*fields, NATIVE_FLAG_COLUMN]
    write_tsv(output, result.rows, out_fields)
    write_tsv(audit / "flag_delta.tsv", delta_rows(result), DELTA_FIELDS)
    write_tsv(audit / "gained_genes.tsv", result.gained, GAINED_FIELDS)
    write_status(
        audit / "status.json",
        COMPLETED if rows else NO_HITS,
        dram_version=dram_version,
        checks=result.checks,
        genes=len(rows),
        genes_gained=len(result.gained),
        pfam_description_form=pfam_description_form(rows, fields),
        # Ordinary DRAM-v has no auxiliary score; such genes cannot be high-confidence AMGs.
        auxiliary_score_column="present" if "auxiliary_score" in fields else "absent",
        context_verified_genes=sum(row.get("context_status") == CONTEXT_VERIFIED for row in rows),
        native_table=str(native),
    )


def main() -> int:
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--native", type=Path, required=True, help="annotations.tsv as written by DRAM")
    parser.add_argument("--output", type=Path, required=True, help="corrected annotations table")
    parser.add_argument("--audit", type=Path, required=True, help="directory for the correction audit")
    parser.add_argument(
        "--producer-status",
        type=Path,
        help="status.json of the viral_annotation DRAM-v producer (absent for an imported table)",
    )
    args = parser.parse_args()
    run(args.native, args.output, args.audit, args.producer_status)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
