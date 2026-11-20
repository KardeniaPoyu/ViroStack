"""Flag catalog representatives that look like bacterial chromosome or plasmid fragments.

Rule of the original study, per vOTU:
  likely_bacterial = geNomAD chromosome_score > virus_score, or >= N ribosomal-protein genes
  plasmid_like     = not likely_bacterial and plasmid_score > virus_score
Ribosomal-protein genes are DRAM-v genes whose annotation text matches a pattern. A criterion
whose source is missing, or that has no row for the vOTU (geNomAD did not score it, DRAM-v did
not annotate it, e.g. below its minimum contig size), is not_applicable; a flag that depends on it
is then unresolved instead of false. Nothing is filtered: every catalog vOTU gets one row.
"""

from __future__ import annotations

import argparse
import math
import re
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "workflow/scripts"))
from lib.fasta import sequence_lengths  # noqa: E402
from lib.states import COMPLETED, EMPTY_CANDIDATES, NOT_APPLICABLE, write_status  # noqa: E402
from lib.tables import read_tsv, write_tsv  # noqa: E402

SCORES = ("virus_score", "chromosome_score", "plasmid_score")
FIELDS = [
    "votu",
    "genomad_virus_score",
    "genomad_chromosome_score",
    "genomad_plasmid_score",
    "ribosomal_protein_genes",
    "genomad_criterion",
    "ribosomal_criterion",
    "likely_bacterial",
    "plasmid_like",
    "flags",
    "reason",
]
TRUE, FALSE, UNRESOLVED = "true", "false", "unresolved"


def score(value: str, where: str) -> float:
    try:
        parsed = float(value)
    except ValueError:
        raise ValueError(f"{where}: score {value!r} is not a number") from None
    if not math.isfinite(parsed) or not 0 <= parsed <= 1:
        raise ValueError(f"{where}: score {value!r} is outside [0, 1]")
    return parsed


def read_genomad(path: Path, catalog: set[str]) -> dict[str, dict[str, float]]:
    """geNomAD aggregated classification keyed by sequence; unknown or duplicate IDs are errors."""
    _, rows = read_tsv(path, required=("seq_name", *SCORES))
    scores: dict[str, dict[str, float]] = {}
    for row in rows:
        name = row["seq_name"]
        if not name or name in scores:
            raise ValueError(f"{path}: blank or duplicate seq_name {name!r}")
        if name not in catalog:
            raise ValueError(f"{path}: seq_name {name!r} is not a catalog representative")
        scores[name] = {key: score(row[key], f"{path}/{name}") for key in SCORES}
    if catalog and not scores:
        raise ValueError(f"{path}: no geNomAD scores for any catalog representative")
    return scores


def count_ribosomal(path: Path, catalog: set[str], pattern: re.Pattern, columns: list[str]) -> dict[str, int]:
    """Ribosomal-protein genes per annotated scaffold (0 included); a non-catalog scaffold is an error."""
    _, rows = read_tsv(path, required=("scaffold", *columns))
    counts: dict[str, int] = {}
    for row in rows:
        scaffold = row["scaffold"]
        if scaffold not in catalog:
            raise ValueError(f"{path}: DRAM-v scaffold {scaffold!r} is not a catalog representative")
        hit = bool(pattern.search(" ".join(row[column] for column in columns)))
        counts[scaffold] = counts.get(scaffold, 0) + hit
    return counts


def genomad_part(votu: str, scores: dict | None) -> tuple[str, list[str], dict]:
    if scores is None:
        return NOT_APPLICABLE, ["geNomAD not_applicable: no aggregated classification"], {}
    if votu not in scores:
        return NOT_APPLICABLE, ["geNomAD not_applicable: vOTU absent from classification"], {}
    values = scores[votu]
    notes = []
    if values["chromosome_score"] > values["virus_score"]:
        notes.append(
            f"chromosome_score {values['chromosome_score']:g} > virus_score {values['virus_score']:g}"
        )
    return COMPLETED, notes, values


def classify(votu: str, scores: dict | None, ribosomal: dict | None, minimum: int) -> dict[str, object]:
    """One output row; see the module docstring for the rule."""
    genomad_state, reasons, values = genomad_part(votu, scores)
    chromosome = genomad_state == COMPLETED and values["chromosome_score"] > values["virus_score"]
    genes = None
    ribosomal_state = NOT_APPLICABLE
    if ribosomal is None:
        reasons.append("ribosomal proteins not_applicable: no DRAM-v annotation")
    elif votu not in ribosomal:
        reasons.append("ribosomal proteins not_applicable: vOTU absent from DRAM-v annotation")
    else:
        ribosomal_state = COMPLETED
        genes = ribosomal[votu]
        if genes >= minimum:
            reasons.append(f"{genes} ribosomal-protein genes >= {minimum}")
    bacterial_hit = chromosome or (genes is not None and genes >= minimum)
    if bacterial_hit:
        likely = TRUE
    elif NOT_APPLICABLE in (genomad_state, ribosomal_state):
        likely = UNRESOLVED
    else:
        likely = FALSE
    plasmid = plasmid_flag(likely, genomad_state, values, reasons)
    flags = [
        name for name, value in (("likely_bacterial", likely), ("plasmid_like", plasmid)) if value == TRUE
    ]
    return {
        "votu": votu,
        "genomad_virus_score": values.get("virus_score"),
        "genomad_chromosome_score": values.get("chromosome_score"),
        "genomad_plasmid_score": values.get("plasmid_score"),
        "ribosomal_protein_genes": genes,
        "genomad_criterion": genomad_state,
        "ribosomal_criterion": ribosomal_state,
        "likely_bacterial": likely,
        "plasmid_like": plasmid,
        "flags": ";".join(flags) if flags else "none",
        "reason": "; ".join(reasons) if reasons else "no criterion met",
    }


def plasmid_flag(likely: str, genomad_state: str, values: dict, reasons: list[str]) -> str:
    if likely == TRUE:
        return FALSE
    if genomad_state != COMPLETED:
        return NOT_APPLICABLE
    if values["plasmid_score"] <= values["virus_score"]:
        return FALSE
    if likely == UNRESOLVED:
        reasons.append("plasmid_score > virus_score but likely_bacterial is unresolved")
        return UNRESOLVED
    reasons.append(f"plasmid_score {values['plasmid_score']:g} > virus_score {values['virus_score']:g}")
    return TRUE


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--catalog", required=True, type=Path)
    parser.add_argument("--genomad", default="", help="aggregated classification; empty: not_applicable")
    parser.add_argument("--dramv", default="", help="DRAM-v annotations; empty: not_applicable")
    parser.add_argument("--min-ribosomal-genes", required=True, type=int)
    parser.add_argument("--ribosomal-pattern", required=True)
    parser.add_argument("--ribosomal-columns", required=True, nargs="+")
    parser.add_argument("--outdir", required=True, type=Path)
    args = parser.parse_args()
    if args.min_ribosomal_genes < 1:
        raise ValueError("min_ribosomal_protein_genes must be a positive integer")
    if not args.genomad and not args.dramv:
        raise ValueError("contamination_flags needs a geNomAD classification or a DRAM-v table")
    pattern = re.compile(args.ribosomal_pattern)
    catalog = set(sequence_lengths(args.catalog))
    scores = read_genomad(Path(args.genomad), catalog) if args.genomad else None
    ribosomal = (
        count_ribosomal(Path(args.dramv), catalog, pattern, args.ribosomal_columns) if args.dramv else None
    )
    rows = [classify(votu, scores, ribosomal, args.min_ribosomal_genes) for votu in sorted(catalog)]
    write_tsv(args.outdir / "votu_flags.tsv", rows, FIELDS)
    tally = Counter(row["likely_bacterial"] for row in rows)
    write_status(
        args.outdir / "status.json",
        COMPLETED if rows else EMPTY_CANDIDATES,
        votus=len(rows),
        genomad_scored=sum(row["genomad_criterion"] == COMPLETED for row in rows),
        dramv_annotated=sum(row["ribosomal_criterion"] == COMPLETED for row in rows),
        genomad_criterion=COMPLETED if scores is not None else NOT_APPLICABLE,
        ribosomal_criterion=COMPLETED if ribosomal is not None else NOT_APPLICABLE,
        likely_bacterial=tally[TRUE],
        unresolved=tally[UNRESOLVED],
        plasmid_like=sum(row["plasmid_like"] == TRUE for row in rows),
    )
    print(f"votus={len(rows)} likely_bacterial={tally[TRUE]} unresolved={tally[UNRESOLVED]}")


if __name__ == "__main__":
    main()
