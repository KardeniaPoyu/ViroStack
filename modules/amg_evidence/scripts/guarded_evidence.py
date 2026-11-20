"""Check evidence prerequisites while retaining the original analysis helpers."""

import sys as _owner_sys
from pathlib import Path as _OwnerPath

_SOURCE_CONTEXT = _OwnerPath(__file__).resolve().parents[3] / "workflow/scripts/evidence/guarded_evidence.py"
_owner_sys.path.insert(0, str(_SOURCE_CONTEXT.parent))


import argparse
import csv
import shutil
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(_SOURCE_CONTEXT.resolve().parents[1]))
from evidence.amg_context import add_context, likely_bacterial, read_flags  # noqa: E402
from evidence.build_joint_amg_evidence import (  # noqa: E402
    ABUNDANCE_POLICIES,
    HOST_REGION,
    NO_HOST_REGION,
    NOT_CHECKED,
    VIRAL_REGION,
    is_candidate,
)
from lib.cells import ko_ids  # noqa: E402
from lib.states import (  # noqa: E402
    COMPLETED,
    DISABLED,
    EMPTY_CANDIDATES,
    FILTERED_ALL,
    NO_HITS,
    public_state,
    write_status,
)
from lib.tables import read_tsv, write_tsv  # noqa: E402

CONTEXT_VERIFIED = "exact_sequence_verified"
CARRIER_FIELDS = ["scaffold", "likely_bacterial", "carrier_set", "candidate_gene_count"]
CARRIER_SETS = ("included", "excluded", "unknown")


def carrier_set(likely: str, policy: str) -> str:
    """included / excluded (likely_bacterial true and the study excludes such carriers) / unknown."""
    if likely == "true":
        return "excluded" if policy == "exclude" else "included"
    return "included" if likely == "false" else "unknown"


def carrier_selection(annotations: Path, flags: Path | None, policy: str) -> list[dict]:
    """One row per vOTU carrying an AMG candidate gene: its likely_bacterial flag and its set."""
    _, rows = read_tsv(annotations, required=("scaffold", "amg_flags"))
    counts = Counter(row["scaffold"] for row in rows if row["scaffold"] and is_candidate(row["amg_flags"]))
    table = read_flags(flags) if flags else None
    carriers = []
    for scaffold in sorted(counts):
        if table is not None and scaffold not in table:
            raise ValueError(f"AMG carrier {scaffold} is absent from the contamination flags")
        likely = table[scaffold]["likely_bacterial"] if table is not None else "not_run"
        carriers.append(
            {
                "scaffold": scaffold,
                "likely_bacterial": likely,
                "carrier_set": carrier_set(likely, policy),
                "candidate_gene_count": counts[scaffold],
            }
        )
    return carriers


def amg_status(path, annotations, checkv, abundance, genes, regions, carriers, policy, abundance_policy):
    """Record why genes.tsv has the rows it has; the tiers themselves are not recomputed."""
    annotation_fields, annotation_rows = read_tsv(annotations)
    catalog_rows = {
        name: len(read_tsv(table)[1]) for name, table in (("checkv", checkv), ("abundance", abundance))
    }
    _, candidates = read_tsv(genes)
    if not annotation_rows and not any(catalog_rows.values()):
        state = EMPTY_CANDIDATES
        reason = "empty catalog: no DRAM-v genes, CheckV rows or abundance rows"
    elif not candidates and any(row["carrier_set"] == "excluded" for row in carriers):
        state = NO_HITS
        reason = "every AMG candidate gene is on an excluded likely-bacterial carrier"
    elif not candidates:
        state = NO_HITS
        reason = "no DRAM-v gene carries an AMG flag other than F"
    else:
        state, reason = COMPLETED, "AMG candidate genes tiered"
    tiers = {tier: 0 for tier in ("high_confidence", "review", "not_supported")}
    for row in candidates:
        tiers[row["evidence_tier"]] += 1
    write_status(
        path,
        state,
        reason=reason,
        dramv_genes=len(annotation_rows),
        checkv_rows=catalog_rows["checkv"],
        abundance_rows=catalog_rows["abundance"],
        candidate_genes=len(candidates),
        tiers=tiers,
        # Ordinary DRAM-v annotation has no auxiliary score, so it supports review tiers only.
        auxiliary_score_column="present" if "auxiliary_score" in annotation_fields else "absent",
        context_verified_genes=sum(row.get("context_status") == CONTEXT_VERIFIED for row in annotation_rows),
        # CheckV host regions: a gene overlapping one cannot be high confidence (not_checked: no table).
        checkv_regions="checked" if regions else "not_checked",
        genes_in_checkv_host_region=sum(row["checkv_region"] == HOST_REGION for row in candidates),
        # Each gene's place against the host regions (B4-D8); without coordinates for its carrier, a
        # carrier contamination above 0 keeps a gene out of high confidence, unknown does not.
        checkv_region_genes={
            state: sum(row["checkv_region"] == state for row in candidates)
            for state in (HOST_REGION, VIRAL_REGION, NO_HOST_REGION, NOT_CHECKED)
        },
        genes_checkv_contamination_unknown=sum(
            row["checkv_contamination_state"] == "unknown" for row in candidates
        ),
        genes_contamination_without_host_coordinates=sum(
            "checkv_contamination_without_host_coordinates" in row["review_reason"].split(";")
            for row in candidates
        ),
        # The matrix detection, positive samples and maximum TPM come from, for every AMG table (B4-D6).
        abundance=str(abundance),
        abundance_policy=abundance_policy,
        # Detection is reported next to the tier and does not change it.
        genes_detected_in_samples=sum(row["detected_in_samples"] == "true" for row in candidates),
        # Carriers of candidate genes: kept (included, unknown = flag unresolved or not run) or excluded.
        likely_bacterial_carriers=policy,
        carriers={name: sum(row["carrier_set"] == name for row in carriers) for name in CARRIER_SETS},
    )


def amg(args):
    args.demote_likely_bacterial = args.demote_likely_bacterial == "true"
    # Stage all three artifacts so an unsupported tier cannot be published.
    target = Path(args.output)
    target.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=target.parent) as tmp:
        temp = Path(tmp)
        genes, votu, qc = (temp / "genes.tsv", temp / "votu.tsv", temp / "qc.tsv")
        demote = []
        if args.demote_likely_bacterial:
            # Opt-in tier change: genes on vOTUs flagged likely_bacterial=true cannot be high_confidence.
            if not args.flags:
                raise ValueError("demote_likely_bacterial requires contamination flags")
            listed = temp / "demote.txt"
            listed.write_text("".join(f"{name}\n" for name in sorted(likely_bacterial(Path(args.flags)))))
            demote = ["--demote-scaffolds", str(listed)]
        regions = ["--checkv-regions", args.checkv_regions] if args.checkv_regions else []
        if args.likely_bacterial_carriers == "exclude" and not args.flags:
            raise ValueError("likely_bacterial_carriers exclude requires contamination flags")
        flags = Path(args.flags) if args.flags else None
        carriers = carrier_selection(Path(args.annotations), flags, args.likely_bacterial_carriers)
        excluded = [row["scaffold"] for row in carriers if row["carrier_set"] == "excluded"]
        exclude = []
        if args.likely_bacterial_carriers == "exclude":
            # Opt-in: genes on likely-bacterial carriers leave every AMG table; carriers.tsv lists them.
            listed = temp / "exclude.txt"
            listed.write_text("".join(f"{name}\n" for name in excluded))
            exclude = ["--exclude-scaffolds", str(listed)]
        selection = temp / "carriers.tsv"
        write_tsv(selection, carriers, CARRIER_FIELDS)
        subprocess.run(
            [
                sys.executable,
                args.script,
                "--annotations",
                args.annotations,
                "--checkv",
                args.checkv,
                "--abundance",
                args.abundance,
                "--abundance-policy",
                args.abundance_policy,
                "--output",
                str(genes),
                "--votu-summary",
                str(votu),
                "--qc-summary",
                str(qc),
                "--max-contamination",
                str(args.max_contamination),
                *demote,
                *exclude,
                *regions,
            ],
            check=True,
        )
        with genes.open(newline="") as f:
            reader = csv.DictReader(f, delimiter="\t")
            if not reader.fieldnames or not {"evidence_tier", "context_status"} <= set(reader.fieldnames):
                raise ValueError("AMG evidence missing tier or context status")
            for row in reader:
                if (
                    row["evidence_tier"] == "high_confidence"
                    and row["context_status"] != "exact_sequence_verified"
                ):
                    raise ValueError(
                        "High-confidence AMG requires exact_sequence_verified DRAM-v context; ordinary or unknown context is insufficient"
                    )
        # Report-only context columns; tiers above are final and are not read again.
        add_context(
            genes,
            Path(args.annotations),
            Path(args.catalog) if args.catalog else None,
            Path(args.flags) if args.flags else None,
            args.end_window,
            args.mobile_window,
            args.mobile_pattern,
        )
        state = temp / "status.json"
        amg_status(
            state,
            Path(args.annotations),
            Path(args.checkv),
            Path(args.abundance),
            genes,
            args.checkv_regions,
            carriers,
            args.likely_bacterial_carriers,
            args.abundance_policy,
        )
        for src, dest in (
            (genes, args.output),
            (votu, args.votu_summary),
            (qc, args.qc_summary),
            (selection, args.carriers),
            (state, args.status),
        ):
            Path(dest).parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(src, dest)


KO_SOURCES = (("dramv_state", "dramv_ko_ids"), ("eggnog_state", "eggnog_ko"))
# States a KO source of the master table can have (lib/states.py; an earlier table's words, such as
# succeeded, provided or not_run, are read through public_state).
KO_SOURCE_STATES = {COMPLETED, NO_HITS, EMPTY_CANDIDATES, FILTERED_ALL, DISABLED}


def check_ko_sources(path):
    """Check the master table's KO sources; True when one of them ran over the representatives.

    A source ran when its state is completed (with its KO column) or no_hits. A table without rows (an
    empty catalog) and a table whose sources all are disabled are legal: the KEGG tables are then
    header-only with the state empty_candidates or unavailable (audit V34), never a zero-hit result.
    """
    with open(path, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        fields = reader.fieldnames or []
        if len(fields) != len(set(fields)) or "votu" not in fields:
            raise ValueError("Invalid master annotation header")
        if not any(state in fields for state, _ in KO_SOURCES):
            raise ValueError("KEGG master must declare DRAM-v or eggNOG source state")
        rows = list(reader)
    if any(None in row or any(v is None for v in row.values()) for row in rows):
        raise ValueError("Malformed master annotation rows")
    if not rows:
        return True
    states = {}
    for state, column in KO_SOURCES:
        if state not in fields:
            continue
        values = {row[state] for row in rows}
        if len(values) != 1:
            raise ValueError("KO source state must be consistent across catalog rows")
        try:
            states[state] = public_state(next(iter(values)))
        except ValueError:
            states[state] = None
        if states[state] not in KO_SOURCE_STATES:
            raise ValueError("Unknown KO source state")
    for state, column in KO_SOURCES:
        if column in fields and states.get(state) != COMPLETED:
            if any(ko_ids(row[column]) for row in rows):
                raise ValueError("KO values contradict their source state")
    return any(
        states.get(state) == NO_HITS or (states.get(state) == COMPLETED and column in fields)
        for state, column in KO_SOURCES
    )


def kegg(args):
    ran = check_ko_sources(args.master)
    subprocess.run(
        [
            sys.executable,
            args.script,
            "--master",
            args.master,
            "--abundance",
            args.abundance,
            "--metadata",
            args.metadata,
            "--kofam-dir",
            args.kofam_dir,
            "--outdir",
            args.outdir,
            "--likely-bacterial-carriers",
            args.likely_bacterial_carriers,
            *([] if ran else ["--no-ko-source"]),
        ],
        check=True,
    )


def main():
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers(dest="mode", required=True)
    p = sub.add_parser("amg")
    for name in (
        "script",
        "annotations",
        "checkv",
        "abundance",
        "output",
        "votu-summary",
        "qc-summary",
        "carriers",
        "status",
    ):
        p.add_argument("--" + name, required=True)
    p.add_argument("--max-contamination", type=float, required=True)
    p.add_argument(
        "--abundance-policy",
        choices=ABUNDANCE_POLICIES,
        required=True,
        help="policy of the --abundance TPM matrix (explicit: a named matrix); written to the tables",
    )
    p.add_argument("--catalog", required=True, help="catalog FASTA for contig lengths; empty: not_applicable")
    p.add_argument(
        "--checkv-regions", required=True, help="CheckV contamination.tsv of the same run; empty: not_checked"
    )
    p.add_argument("--flags", required=True, help="contamination_flags votu_flags.tsv; empty: not_run")
    p.add_argument("--end-window", type=int, required=True)
    p.add_argument("--mobile-window", type=int, required=True)
    p.add_argument("--mobile-pattern", required=True)
    p.add_argument("--demote-likely-bacterial", choices=("true", "false"), required=True)
    p.add_argument("--likely-bacterial-carriers", choices=("keep", "exclude"), required=True)
    p = sub.add_parser("kegg")
    for name in ("script", "master", "abundance", "metadata", "kofam-dir", "outdir"):
        p.add_argument("--" + name, required=True)
    p.add_argument("--likely-bacterial-carriers", choices=("keep", "exclude"), required=True)
    args = parser.parse_args()
    (amg if args.mode == "amg" else kegg)(args)


if __name__ == "__main__":
    main()
