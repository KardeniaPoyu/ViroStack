"""SILVA similarity of eukaryotic-model rRNA: query split, hit merge and per-sequence LCA.

Split and merge exist so that Snakemake can run one single-thread blastn per chunk. Chunks are
contiguous and keep the query order, so concatenating the chunk hit tables in chunk order gives
the rows a single run over the whole query would give (blastn scores each query on its own).

LCA rule (ported from the source study, one choice, stated in docs/modules/README.md):

* a hit counts only if the query bases it spans (``qend - qstart + 1``) are at least
  ``min_query_coverage`` of the query length (the gapped alignment length is not a query span);
* per query, the best bitscore among counting hits sets the cut-off: hits with
  ``bitscore >= bitscore_fraction * best`` are kept;
* the LCA is the longest common prefix of the kept hits' SILVA taxonomy paths (split on ``;``);
* a query without a counting hit is ``no_hit``; an empty common prefix is ``unresolved``.

blastn returns at most ``max_target_seqs`` targets per query. When a query has that many targets
and even the weakest of them (by its best HSP) reaches the cut-off, targets beyond the cap could
have been kept too, so the LCA may be too specific: ``lca_may_be_truncated`` is ``true``. The same
holds for a ``no_hit`` query at the cap, whose unseen targets could have counted. The rule assumes
blastn's cap keeps the best-scoring targets.
"""

from __future__ import annotations

import argparse
import gzip
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "workflow/scripts"))
from lib.fasta import read_fasta  # noqa: E402

# The blastn -outfmt 6 columns of the rule, in order.
HIT_FIELDS = ["qseqid", "stitle", "pident", "length", "qlen", "slen", "evalue", "bitscore", "qstart", "qend"]
HIT_COLUMNS = len(HIT_FIELDS)
LCA_FIELDS = [
    "query_id",
    "sample",
    "query_length",
    "n_hits_used",
    "best_pident",
    "best_bitscore",
    "lca",
    "domain",
    "level2",
    "level3",
    "level4",
    "state",
    "targets_returned",
    "target_cap_reached",
    "lca_may_be_truncated",
]


def read_records(path: Path) -> list[tuple[str, str]]:
    """Complete FASTA records (header line without ``>``, sequence), in file order."""
    records: list[tuple[str, str]] = []
    header = None
    parts: list[str] = []
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            if header is not None:
                records.append((header, "".join(parts)))
            header, parts = line[1:], []
        elif line.strip():
            if header is None:
                raise ValueError(f"{path}: sequence data before the first header")
            parts.append(line.strip())
    if header is not None:
        records.append((header, "".join(parts)))
    return records


def chunk_sizes(total: int, chunks: int) -> list[int]:
    """Sizes of ``chunks`` contiguous parts of ``total`` items; the first parts take the remainder."""
    if chunks < 1:
        raise ValueError("silva_chunks must be at least 1")
    base, extra = divmod(total, chunks)
    return [base + (1 if index < extra else 0) for index in range(chunks)]


def split_query(query: Path, outputs: list[Path]) -> list[int]:
    """Write the query into exactly ``len(outputs)`` contiguous chunk files (some may be empty)."""
    records = read_records(query)
    sizes = chunk_sizes(len(records), len(outputs))
    start = 0
    for path, size in zip(outputs, sizes):
        path.parent.mkdir(parents=True, exist_ok=True)
        text = "".join(f">{header}\n{sequence}\n" for header, sequence in records[start : start + size])
        path.write_text(text, encoding="utf-8")
        start += size
    return sizes


def merge_hits(chunk_hits: list[Path], output: Path) -> int:
    """Concatenate chunk hit tables in the given order; every row must have the blast columns."""
    rows = 0
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", encoding="utf-8") as out:
        for path in chunk_hits:
            for line in Path(path).read_text(encoding="utf-8").splitlines():
                if not line:
                    continue
                if len(line.split("\t")) != HIT_COLUMNS:
                    raise ValueError(f"{path}: hit row without {HIT_COLUMNS} columns (truncated write?)")
                out.write(line + "\n")
                rows += 1
    return rows


def read_taxonomy(path: Path) -> dict[str, str]:
    """Short SILVA identifier to taxonomy path from the ``silva_tax.tsv(.gz)`` table."""
    opener = gzip.open if str(path).endswith(".gz") else open
    taxonomy: dict[str, str] = {}
    with opener(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t", 2)
            if len(fields) != 3:
                raise ValueError(f"{path}: taxonomy row without three columns")
            taxonomy[fields[0]] = fields[2]
    return taxonomy


def split_path(text: str) -> list[str]:
    """Taxonomy path as ranks; the trailing ``;`` SILVA writes leaves no empty rank."""
    return [rank for rank in text.split(";") if rank != ""]


def common_prefix(paths: list[list[str]]) -> list[str]:
    """Longest rank-by-rank prefix shared by all paths."""
    prefix: list[str] = []
    for ranks in zip(*paths):
        if len(set(ranks)) != 1:
            break
        prefix.append(ranks[0])
    return prefix


def read_hits(path: Path) -> list[dict]:
    """Parse the blast table; malformed rows are errors."""
    hits = []
    for number, line in enumerate(Path(path).read_text(encoding="utf-8").splitlines(), start=1):
        if not line:
            continue
        fields = line.split("\t")
        if len(fields) != HIT_COLUMNS:
            raise ValueError(f"{path}:{number}: expected {HIT_COLUMNS} columns, found {len(fields)}")
        try:
            hits.append(
                {
                    "query": fields[0],
                    "subject": fields[1],
                    "pident": float(fields[2]),
                    "length": int(fields[3]),
                    "qlen": int(fields[4]),
                    "bitscore": float(fields[7]),
                    "query_span": abs(int(fields[9]) - int(fields[8])) + 1,
                }
            )
        except ValueError as error:
            raise ValueError(f"{path}:{number}: non-numeric hit field ({error})") from error
        if hits[-1]["query_span"] > hits[-1]["qlen"]:
            raise ValueError(f"{path}:{number}: query coordinates beyond the query length")
    return hits


def format_number(value: float) -> str:
    return f"{value:.6g}"


def classify(
    queries: dict[str, int],
    hits: list[dict],
    taxonomy: dict[str, str],
    bitscore_fraction: float,
    min_query_coverage: float,
    max_target_seqs: int,
) -> list[dict]:
    """One LCA row per query, in query order. ``queries`` maps identifier to sequence length."""
    by_query: dict[str, list[dict]] = {}
    targets: dict[str, dict[str, float]] = {}
    for hit in hits:
        if hit["query"] not in queries:
            raise ValueError(f"hit for unknown query {hit['query']}")
        if hit["query"] not in targets:
            targets[hit["query"]] = {}
        best_of_target = targets[hit["query"]]
        if hit["bitscore"] > best_of_target.get(hit["subject"], float("-inf")):
            best_of_target[hit["subject"]] = hit["bitscore"]
        if hit["query_span"] >= min_query_coverage * hit["qlen"]:
            if hit["query"] not in by_query:
                by_query[hit["query"]] = []
            by_query[hit["query"]].append(hit)
    rows = []
    for query, length in queries.items():
        row = dict.fromkeys(LCA_FIELDS, "NA")
        row.update(query_id=query, sample=query.split("|", 1)[0], query_length=length)
        returned = targets.get(query, {})
        at_cap = len(returned) >= max_target_seqs
        row.update(targets_returned=len(returned), target_cap_reached=str(at_cap).lower())
        kept = by_query.get(query, [])
        if not kept:
            row.update(n_hits_used=0, lca="", domain="no_hit", state="no_hit")
            row["lca_may_be_truncated"] = str(at_cap).lower()
            rows.append(row)
            continue
        best = max(hit["bitscore"] for hit in kept)
        cutoff = bitscore_fraction * best
        kept = [hit for hit in kept if hit["bitscore"] >= cutoff]
        paths = []
        for hit in kept:
            if hit["subject"] not in taxonomy:
                raise ValueError(f"subject {hit['subject']} is missing from the SILVA taxonomy table")
            paths.append(split_path(taxonomy[hit["subject"]]))
        prefix = common_prefix(paths)
        ranks = prefix + ["NA"] * (4 - len(prefix))
        row.update(
            n_hits_used=len(kept),
            best_pident=format_number(max(hit["pident"] for hit in kept)),
            best_bitscore=format_number(best),
            lca=";".join(prefix),
            domain=ranks[0] if prefix else "unresolved",
            level2=ranks[1],
            level3=ranks[2],
            level4=ranks[3],
            state="assigned" if prefix else "unresolved",
            lca_may_be_truncated=str(at_cap and min(returned.values()) >= cutoff).lower(),
        )
        rows.append(row)
    return rows


def write_lca(rows: list[dict], output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", encoding="utf-8") as out:
        out.write("\t".join(LCA_FIELDS) + "\n")
        for row in rows:
            out.write("\t".join(str(row[field]) for field in LCA_FIELDS) + "\n")


def run_lca(args: argparse.Namespace) -> None:
    if not 0 < args.bitscore_fraction <= 1 or not 0 <= args.min_query_coverage <= 1:
        raise ValueError("bitscore fraction must be in (0, 1] and query coverage in [0, 1]")
    if args.max_target_seqs < 1:
        raise ValueError("max_target_seqs must be at least 1")
    queries: dict[str, int] = {}
    for identifier, sequence in read_fasta(args.query):
        if identifier in queries:
            raise ValueError(f"{args.query}: duplicate query identifier {identifier}")
        queries[identifier] = len(sequence)
    rows = classify(
        queries,
        read_hits(args.hits),
        read_taxonomy(args.taxonomy),
        args.bitscore_fraction,
        args.min_query_coverage,
        args.max_target_seqs,
    )
    write_lca(rows, args.output)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = parser.add_subparsers(dest="command", required=True)
    split = sub.add_parser("split")
    split.add_argument("--query", type=Path, required=True)
    split.add_argument("--chunks", type=Path, nargs="+", required=True)
    merge = sub.add_parser("merge")
    merge.add_argument("--hits", type=Path, nargs="+", required=True)
    merge.add_argument("--output", type=Path, required=True)
    lca = sub.add_parser("lca")
    lca.add_argument("--query", type=Path, required=True)
    lca.add_argument("--hits", type=Path, required=True)
    lca.add_argument("--taxonomy", type=Path, required=True)
    lca.add_argument("--bitscore-fraction", type=float, required=True)
    lca.add_argument("--min-query-coverage", type=float, required=True)
    lca.add_argument("--max-target-seqs", type=int, required=True)
    lca.add_argument("--output", type=Path, required=True)
    return parser


def main(argv: list[str] | None = None) -> None:
    args = build_parser().parse_args(argv)
    try:
        if args.command == "split":
            split_query(args.query, args.chunks)
        elif args.command == "merge":
            merge_hits(args.hits, args.output)
        else:
            run_lca(args)
    except ValueError as error:
        raise SystemExit(f"euk_rrna: {error}") from error


if __name__ == "__main__":
    main()
