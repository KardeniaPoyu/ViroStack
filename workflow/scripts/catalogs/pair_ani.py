"""Pair ANI and coverage from BLAST alignment columns, each query and target base used at most once.

ViroStack's own method (owner decision B3-D1, audit V03) and the default of `viral_catalog`
(`ani_method: unique_columns`). The vendored CheckV `anicalc.py` (kept as `ani_method: checkv_anicalc`)
weights each HSP's percent identity by its length and takes coverage as the union of HSP intervals:
a base inside duplicated or overlapping HSPs counts more than once in the identity, and identity and
coverage come from different sets of columns. Here both come from one set of alignment columns.

Per (query, target) pair, self-hits excluded:

1. HSPs with an E-value above 1e-3 are dropped, as CheckV anicalc's `prune_alns` does. A pair with
   none left gets no row.
2. The remaining HSPs are taken in a fixed order, independent of the order of the BLAST table:
   bitscore descending, then alignment length descending, then qstart, sstart, qend, send ascending.
3. Each HSP is expanded into alignment columns from BLAST's `btop`. A column is accepted only when
   neither its query position nor its target position was used by a column accepted before. A gap
   column has a position on one sequence only and is judged by that position. Target positions run
   from sstart to send, so a minus-strand HSP walks the target downwards.
4. pid = identical columns / accepted columns, gap columns counted as non-identical (BLAST's pident
   convention); qcov and tcov = distinct query or target positions in accepted columns / qlen or slen.
   All three are percentages rounded to two decimals, as anicalc wrote them; aniclust compares these
   rounded values with its thresholds (an edge needs pid >= min_ani, qcov >= min_qcov, tcov >= min_tcov).

`-o` writes `qname tname num_alns pid qcov tcov` (the table CheckV aniclust reads; `num_alns` is the
number of HSPs with at least one accepted column). `--audit` writes one row per output pair:

- `hsps`: HSPs after the E-value filter; `hsps_used`: those with an accepted column (= `num_alns`).
- `aligned_columns`: columns of all those HSPs; `accepted_columns` (of which `identical_columns` and
  `accepted_gap_columns`); `trimmed_columns` = aligned - accepted.
- `query_positions`, `target_positions`: distinct positions behind qcov and tcov.
- `meets_thresholds`: the row passes min_ani, min_qcov and min_tcov in the order of step 2, as aniclust
  tests its ANI row (min_tcov applied to tcov, the target's coverage).
- `order_search`, `orders_checked`, `pid_min` ... `tcov_max`, `order_sensitive`: whether another valid
  HSP order moves the pair across the thresholds. Only HSPs that overlap another HSP on the query or
  the target can change places with an effect. `no_trimmed_columns`: no column was trimmed, so every
  order gives the same columns. `cannot_meet_coverage`: even the union of HSP intervals stays below a
  coverage threshold, so no order can pass. `all_permutations`: every order of the overlapping HSPs
  (at most PERMUTATION_LIMIT of them) was evaluated. `fixed_alternatives`: more overlapping HSPs; the
  default order plus bitscore with reversed tie-breaks and length first were evaluated, so the flag
  can miss an order. The min/max columns range over the orders checked.
- `checkv_anicalc_pid`, `checkv_anicalc_qcov`, `checkv_anicalc_tcov`, `checkv_anicalc_meets_thresholds`:
  the same pair by the vendored anicalc formulas (HSP-length-weighted identity, union of intervals),
  for comparing the two methods; nothing else reads them.
- `shorter_sequence_coverage`, `passes_only_in_reverse` (audit V33 part (a)): both directions of a pair
  have a row, but aniclust visits sequences from the longest down (on equal length in catalog FASTA
  order) and only the first one visited takes an edge, so a pair can join a vOTU only through its
  forward row, whose query is the longer sequence. `shorter_sequence_coverage` is the coverage of the
  pair's shorter sequence in this row: tcov in a forward row, qcov in a reverse row.
  `passes_only_in_reverse` is true on a reverse row that passes min_ani, min_tcov on the shorter
  sequence and min_qcov on the longer one, when the pair's forward row does not pass or is absent: the
  pair meets the thresholds only in the direction clustering does not use. On equal length the order
  comes from ``rank`` (the catalog FASTA; `build_catalog.py` passes it); without it (this script on its
  own) the target counts as the shorter sequence and no equal-length pair is marked. Neither column
  changes the ANI table, so clustering is unchanged; whether such pairs should join is a separate rule
  (V33 part (b)).

The input is a tab-separated BLAST table whose first line names its columns (BLAST field names, for
example `qaccver saccver pident length ... btop`); `--columns` names the columns of a table without
that line (`std` stands for BLAST's twelve standard fields). Columns are found by name, never by
position. The rows of one query must be contiguous, and within it the rows of one target, as BLAST
writes them; a pair seen again after its rows ended is an error.
"""

from __future__ import annotations

import argparse
import gzip
import itertools
import json
import os
import re
import tempfile
from pathlib import Path

MAX_EVALUE = 1e-3
PERMUTATION_LIMIT = 5
# BLAST's `std` keyword in tabular output (BLAST+ 2.x).
STD_FIELDS = (
    "qaccver",
    "saccver",
    "pident",
    "length",
    "mismatch",
    "gapopen",
    "qstart",
    "qend",
    "sstart",
    "send",
    "evalue",
    "bitscore",
)
QUERY_ID = ("qaccver", "qseqid", "qacc")
TARGET_ID = ("saccver", "sseqid", "sacc")
REQUIRED = (
    "pident",
    "length",
    "mismatch",
    "qstart",
    "qend",
    "sstart",
    "send",
    "evalue",
    "bitscore",
    "qlen",
    "slen",
    "btop",
)
ANI_FIELDS = ["qname", "tname", "num_alns", "pid", "qcov", "tcov"]
AUDIT_FIELDS = [
    "qname",
    "tname",
    "qlen",
    "tlen",
    "hsps",
    "hsps_used",
    "aligned_columns",
    "accepted_columns",
    "identical_columns",
    "accepted_gap_columns",
    "trimmed_columns",
    "query_positions",
    "target_positions",
    "pid",
    "qcov",
    "tcov",
    "meets_thresholds",
    "order_search",
    "orders_checked",
    "pid_min",
    "pid_max",
    "qcov_min",
    "qcov_max",
    "tcov_min",
    "tcov_max",
    "order_sensitive",
    "checkv_anicalc_pid",
    "checkv_anicalc_qcov",
    "checkv_anicalc_tcov",
    "checkv_anicalc_meets_thresholds",
    "shorter_sequence_coverage",
    "passes_only_in_reverse",
]

# Column kinds of a btop run.
MATCH, MISMATCH, TARGET_ONLY, QUERY_ONLY = range(4)
BTOP = re.compile(r"(?:[0-9]+|[^0-9][^0-9])*")
TOKEN = re.compile(r"[0-9]+|[^0-9][^0-9]")


class Hsp:
    """One HSP of a pair, with its btop decoded into runs of columns of one kind."""

    __slots__ = (
        "qstart",
        "qend",
        "sstart",
        "send",
        "length",
        "pident",
        "bitscore",
        "evalue",
        "runs",
        "identical",
        "gaps",
        "qspan",
        "tspan",
        "tstep",
    )

    def __init__(self, row: dict, line: int):
        try:
            self.qstart, self.qend = int(row["qstart"]), int(row["qend"])
            self.sstart, self.send = int(row["sstart"]), int(row["send"])
            self.length = int(row["length"])
            self.pident = float(row["pident"])
            self.bitscore = float(row["bitscore"])
            self.evalue = float(row["evalue"])
            mismatch = int(row["mismatch"])
        except ValueError as error:
            raise ValueError(f"line {line}: not a BLAST alignment row ({error})") from None
        btop = row["btop"]
        if not btop or BTOP.fullmatch(btop) is None:
            raise ValueError(f"line {line}: btop is not a BLAST trace-back string: {btop[:40]!r}")
        runs = []
        identical = mismatches = target_only = query_only = 0
        for token in TOKEN.findall(btop):
            if token[0].isdigit():
                kind, n = MATCH, int(token)
                identical += n
            elif token[0] == "-" and token[1] == "-":
                raise ValueError(f"line {line}: btop has a column without a base: {btop[:40]!r}")
            else:
                kind = TARGET_ONLY if token[0] == "-" else QUERY_ONLY if token[1] == "-" else MISMATCH
                n = 1
                if kind == MISMATCH:
                    mismatches += 1
                elif kind == TARGET_ONLY:
                    target_only += 1
                else:
                    query_only += 1
            if n == 0:
                continue
            if runs and runs[-1][0] == kind:
                runs[-1][1] += n
            else:
                runs.append([kind, n])
        self.runs = runs
        self.identical = identical
        self.gaps = target_only + query_only
        self.qspan = identical + mismatches + query_only
        self.tspan = identical + mismatches + target_only
        self.tstep = -1 if self.send < self.sstart else 1
        columns = identical + mismatches + self.gaps
        # btop must describe exactly the alignment the other columns report.
        if (
            columns != self.length
            or mismatches != mismatch
            or self.qend - self.qstart + 1 != self.qspan
            or abs(self.send - self.sstart) + 1 != self.tspan
            or abs(100.0 * identical / self.length - self.pident) > 0.001
        ):
            raise ValueError(
                f"line {line}: btop disagrees with length, mismatch, pident or coordinates "
                f"({columns} columns, {identical} identical, {mismatches} mismatches, query span "
                f"{self.qspan}, target span {self.tspan})"
            )

    def query_interval(self):
        return self.qstart, self.qend

    def target_interval(self):
        return min(self.sstart, self.send), max(self.sstart, self.send)


def percent(numerator: int | float, denominator: int | float) -> float:
    """A percentage rounded to two decimals, as CheckV anicalc writes it."""
    return round(100.0 * numerator / denominator, 2)


def default_key(h: Hsp):
    return (-h.bitscore, -h.length, h.qstart, h.sstart, h.qend, h.send)


def reversed_ties_key(h: Hsp):
    return (-h.bitscore, h.length, -h.qstart, -h.sstart, -h.qend, -h.send)


def length_first_key(h: Hsp):
    return (-h.length, -h.bitscore, h.qstart, h.sstart, h.qend, h.send)


def accept(hsps: list[Hsp], qlen: int, tlen: int) -> dict:
    """Accept the columns of ``hsps`` in the given order; counts of what was accepted."""
    used_q = bytearray(qlen + 1)
    used_t = bytearray(tlen + 1)
    accepted = identical = gaps = used_hsps = 0
    for h in hsps:
        q, t, step = h.qstart, h.sstart, h.tstep
        before = accepted
        for kind, n in h.runs:
            if kind == TARGET_ONLY:
                low = t if step == 1 else t - n + 1
                window = used_t[low : low + n]
                if window.find(1) == -1:
                    used_t[low : low + n] = b"\x01" * n
                    accepted += n
                    gaps += n
                else:
                    for i in range(n):
                        if not used_t[t + step * i]:
                            used_t[t + step * i] = 1
                            accepted += 1
                            gaps += 1
                t += step * n
            elif kind == QUERY_ONLY:
                window = used_q[q : q + n]
                if window.find(1) == -1:
                    used_q[q : q + n] = b"\x01" * n
                    accepted += n
                    gaps += n
                else:
                    for i in range(n):
                        if not used_q[q + i]:
                            used_q[q + i] = 1
                            accepted += 1
                            gaps += 1
                q += n
            else:
                low = t if step == 1 else t - n + 1
                if used_q[q : q + n].find(1) == -1 and used_t[low : low + n].find(1) == -1:
                    used_q[q : q + n] = b"\x01" * n
                    used_t[low : low + n] = b"\x01" * n
                    accepted += n
                    if kind == MATCH:
                        identical += n
                else:
                    for i in range(n):
                        if not used_q[q + i] and not used_t[t + step * i]:
                            used_q[q + i] = 1
                            used_t[t + step * i] = 1
                            accepted += 1
                            if kind == MATCH:
                                identical += 1
                q += n
                t += step * n
        used_hsps += accepted > before
    return dict(
        accepted=accepted,
        identical=identical,
        gaps=gaps,
        query_positions=used_q.count(1),
        target_positions=used_t.count(1),
        hsps_used=used_hsps,
    )


def summed(hsps: list[Hsp]) -> dict:
    """The counts of ``accept`` for HSPs that share no query and no target position."""
    return dict(
        accepted=sum(h.length for h in hsps),
        identical=sum(h.identical for h in hsps),
        gaps=sum(h.gaps for h in hsps),
        query_positions=sum(h.qspan for h in hsps),
        target_positions=sum(h.tspan for h in hsps),
        hsps_used=len(hsps),
    )


def overlapping(intervals: list[tuple[int, int]]) -> set[int]:
    """Indices of intervals (inclusive) that share a position with another interval."""
    order = sorted(range(len(intervals)), key=lambda i: intervals[i])
    found = set()
    reach = None
    for rank, i in enumerate(order):
        start, end = intervals[i]
        if reach is not None and start <= reach:
            found.add(i)
        if rank + 1 < len(order) and intervals[order[rank + 1]][0] <= end:
            found.add(i)
        reach = end if reach is None else max(reach, end)
    return found


def union_length(intervals: list[tuple[int, int]]) -> int:
    """Positions covered by the union of inclusive intervals (anicalc's compute_cov)."""
    merged = []
    for start, stop in sorted(intervals):
        if merged and start <= merged[-1][1] + 1:
            merged[-1][1] = max(merged[-1][1], stop)
        else:
            merged.append([start, stop])
    return sum(stop - start + 1 for start, stop in merged)


class Thresholds:
    def __init__(self, min_ani: float, min_qcov: float, min_tcov: float):
        self.min_ani, self.min_qcov, self.min_tcov = float(min_ani), float(min_qcov), float(min_tcov)

    def met(self, pid: float, qcov: float, tcov: float) -> bool:
        # aniclust drops an edge when qcov < min_qcov or tcov < min_tcov or ani < min_ani.
        return not (qcov < self.min_qcov or tcov < self.min_tcov or pid < self.min_ani)


def values(counts: dict, qlen: int, tlen: int) -> tuple[float, float, float]:
    return (
        percent(counts["identical"], counts["accepted"]),
        percent(counts["query_positions"], qlen),
        percent(counts["target_positions"], tlen),
    )


def pair_result(hsps: list[Hsp], qlen: int, tlen: int, limits: Thresholds) -> dict:
    """The pair's values in the default order and its order-sensitivity audit.

    ``hsps`` are in the order of the BLAST table, which only the anicalc comparison values use.
    """
    ordered = sorted(hsps, key=default_key)
    moving = sorted(
        overlapping([h.query_interval() for h in ordered])
        | overlapping([h.target_interval() for h in ordered])
    )
    counts = accept(ordered, qlen, tlen) if moving else summed(ordered)
    pid, qcov, tcov = values(counts, qlen, tlen)
    meets = limits.met(pid, qcov, tcov)
    # anicalc's compute_ani and compute_cov, summed in table order as anicalc sums.
    old_pid = round(sum(h.length * h.pident for h in hsps) / sum(h.length for h in hsps), 2)
    old_qcov = percent(union_length([h.query_interval() for h in hsps]), qlen)
    old_tcov = percent(union_length([h.target_interval() for h in hsps]), tlen)
    seen = [(pid, qcov, tcov)]
    aligned = sum(h.length for h in ordered)
    if aligned == counts["accepted"]:
        search = "no_trimmed_columns"
    elif not limits.met(100.0, old_qcov, old_tcov):
        # Accepted positions lie inside the union of HSP intervals, so no order reaches the coverage.
        search = "cannot_meet_coverage"
    else:
        # HSPs that overlap no other HSP keep every column in any order; only the others are permuted.
        fixed = [h for i, h in enumerate(ordered) if i not in set(moving)]
        if len(moving) <= PERMUTATION_LIMIT:
            search = "all_permutations"
            orders = (
                [ordered[i] for i in permutation] + fixed
                for permutation in itertools.permutations(moving)
                if list(permutation) != moving
            )
        else:
            search = "fixed_alternatives"
            orders = (sorted(hsps, key=key) for key in (reversed_ties_key, length_first_key))
        checked = [[id(h) for h in ordered]]
        for order in orders:
            identity = [id(h) for h in order]
            if identity in checked:
                continue
            checked.append(identity)
            seen.append(values(accept(order, qlen, tlen), qlen, tlen))
    return dict(
        counts=counts,
        pid=pid,
        qcov=qcov,
        tcov=tcov,
        meets=meets,
        aligned=aligned,
        search=search,
        seen=seen,
        sensitive=any(limits.met(*other) != meets for other in seen[1:]),
        old=(old_pid, old_qcov, old_tcov),
        old_meets=limits.met(old_pid, old_qcov, old_tcov),
    )


def field_names(columns: str) -> list[str]:
    names = columns.split()
    if names and names[0] == "6":
        names = names[1:]
    expanded = []
    for name in names:
        expanded.extend(STD_FIELDS if name == "std" else [name])
    return expanded


def column_index(header: list[str]) -> dict[str, int]:
    if len(set(header)) != len(header):
        raise ValueError(f"Alignment table names a column twice: {header}")
    index = {name: i for i, name in enumerate(header)}
    missing = [name for name in REQUIRED if name not in index]
    query = next((name for name in QUERY_ID if name in index), None)
    target = next((name for name in TARGET_ID if name in index), None)
    if missing or query is None or target is None:
        raise ValueError(
            "Alignment table lacks BLAST columns "
            + ", ".join(missing + ([] if query else ["qaccver"]) + ([] if target else ["saccver"]))
            + f" (columns: {' '.join(header)})"
        )
    index["qname"], index["tname"] = index[query], index[target]
    return index


def rows(path: Path, columns: str | None):
    """(line number, qname, tname, row) for each alignment row, columns found by name."""
    path = Path(path)
    handle = gzip.open(path, "rt") if path.suffix == ".gz" else path.open()
    with handle:
        header = field_names(columns) if columns else None
        index = column_index(header) if header else None
        for number, line in enumerate(handle, start=1):
            fields = line.rstrip("\n").split("\t")
            if header is None:
                header, index = fields, column_index(fields)
                continue
            if fields == [""]:
                continue
            if len(fields) != len(header):
                raise ValueError(
                    f"{path} line {number}: {len(fields)} columns, the header names {len(header)}"
                )
            row = {name: fields[i] for name, i in index.items()}
            yield number, row["qname"], row["tname"], row


def pairs(path: Path, columns: str | None):
    """(qname, tname, [(line, row)]) per pair, self-hits skipped; pairs must be contiguous."""
    done_queries = set()
    done_targets = set()
    key = None
    block = []
    for number, qname, tname, row in rows(path, columns):
        if (qname, tname) != key:
            if key is not None:
                if block:
                    yield key[0], key[1], block
                if qname == key[0]:
                    done_targets.add(key[1])
                else:
                    done_queries.add(key[0])
                    done_targets = set()
            if qname in done_queries:
                raise ValueError(f"{path} line {number}: rows of query {qname} are not contiguous")
            if tname in done_targets:
                raise ValueError(f"{path} line {number}: rows of pair {qname} {tname} are not contiguous")
            key, block = (qname, tname), []
        if qname != tname:
            block.append((number, row))
    if key is not None and block:
        yield key[0], key[1], block


def reversed_values(result: dict) -> tuple[float, float, float]:
    """pid, qcov and tcov that give an order-sensitive pair the other outcome at the thresholds.

    The minimum (pair meets them) or maximum (it does not) of each value over the orders checked: an
    order that fails has a value below its threshold, so the minima fail too; an order that passes
    has every value at or above, so the maxima pass too.
    """
    pick = min if result["meets"] else max
    return tuple(pick(values[i] for values in result["seen"]) for i in range(3))


def is_reverse(qname: str, tname: str, qlen: int, tlen: int, rank: dict | None) -> bool:
    """Whether aniclust visits the target first, so that it never takes an edge from this row.

    aniclust sorts the catalog FASTA by length, longest first and stable, so on equal length the
    sequence earlier in the FASTA (lower ``rank``) comes first. Without ``rank`` a tie counts as forward.
    """
    if qlen != tlen:
        return qlen < tlen
    if rank is None:
        return False
    for name in (qname, tname):
        if name not in rank:
            raise ValueError(f"Pair {qname} {tname}: {name} is not in the catalog FASTA order")
    return rank[qname] > rank[tname]


def compute(
    alignments: Path,
    ani: Path,
    audit: Path,
    min_ani: float,
    min_qcov: float,
    min_tcov: float,
    columns: str | None = None,
    reversed_outcomes: dict | None = None,
    rank: dict | None = None,
) -> dict:
    """Write the ANI table and the audit table; return counts for the run's status.

    ``reversed_outcomes``, when given, receives ``(qname, tname) -> (pid, qcov, tcov)`` for every
    order-sensitive pair: the values of its other outcome (``reversed_values``). ``rank`` maps each
    sequence to its position in the catalog FASTA; it decides the direction of an equal-length pair
    for ``passes_only_in_reverse`` and changes nothing in the ANI table.
    """
    limits = Thresholds(min_ani, min_qcov, min_tcov)
    summary = dict(
        pairs=0,
        pairs_meeting_thresholds=0,
        pairs_passing_only_in_reverse=0,
        pairs_with_trimmed_columns=0,
        order_sensitive_pairs=0,
        order_search={},
        pairs_meeting_thresholds_checkv_anicalc=0,
        pairs_whose_outcome_differs_from_checkv_anicalc=0,
    )
    Path(ani).parent.mkdir(parents=True, exist_ok=True)
    Path(audit).parent.mkdir(parents=True, exist_ok=True)
    # Whether a reverse row is the pair's only passing row is known once every row is read, so the rows
    # go to a partial file first and get `passes_only_in_reverse` in a second pass.
    handle, partial = tempfile.mkstemp(prefix=Path(audit).name + ".", dir=Path(audit).parent)
    os.close(handle)
    try:
        only_reverse = _write_tables(
            alignments, ani, partial, limits, columns, reversed_outcomes, rank, summary
        )
        with open(partial) as source, Path(audit).open("w") as log:
            log.write("\t".join(AUDIT_FIELDS) + "\n")
            for line in source:
                key = tuple(line.split("\t", 2)[:2])
                log.write(line.rstrip("\n") + "\t" + str(key in only_reverse).lower() + "\n")
    finally:
        os.unlink(partial)
    summary["pairs_passing_only_in_reverse"] = len(only_reverse)
    return summary


def _write_tables(alignments, ani, partial, limits, columns, reversed_outcomes, rank, summary) -> set:
    """The ANI table and the audit rows without their last column; the reverse-only pairs."""
    forward_passing = set()
    reverse_passing = []
    with Path(ani).open("w") as out, open(partial, "w") as log:
        out.write("\t".join(ANI_FIELDS) + "\n")
        for qname, tname, block in pairs(Path(alignments), columns):
            hsps = []
            lengths = set()
            for number, row in block:
                lengths.add((row["qlen"], row["slen"]))
                hsp = Hsp(row, number)
                if hsp.evalue <= MAX_EVALUE:
                    hsps.append(hsp)
            if len(lengths) != 1:
                raise ValueError(f"Pair {qname} {tname} has rows with different qlen or slen")
            if not hsps:
                continue
            qlen, tlen = (int(x) for x in lengths.pop())
            for h in hsps:
                if h.qstart < 1 or h.qend > qlen or min(h.sstart, h.send) < 1 or max(h.sstart, h.send) > tlen:
                    raise ValueError(
                        f"Pair {qname} {tname}: HSP coordinates outside qlen {qlen} or slen {tlen}"
                    )
            result = pair_result(hsps, qlen, tlen, limits)
            counts = result["counts"]
            out.write(
                "\t".join(
                    str(x)
                    for x in (
                        qname,
                        tname,
                        counts["hsps_used"],
                        result["pid"],
                        result["qcov"],
                        result["tcov"],
                    )
                )
                + "\n"
            )
            seen = result["seen"]
            trimmed = result["aligned"] - counts["accepted"]
            reverse = is_reverse(qname, tname, qlen, tlen, rank)
            if reverse and limits.met(result["pid"], result["tcov"], result["qcov"]):
                reverse_passing.append((qname, tname))
            elif not reverse and result["meets"]:
                forward_passing.add((qname, tname))
            record = [
                qname,
                tname,
                qlen,
                tlen,
                len(hsps),
                counts["hsps_used"],
                result["aligned"],
                counts["accepted"],
                counts["identical"],
                counts["gaps"],
                trimmed,
                counts["query_positions"],
                counts["target_positions"],
                result["pid"],
                result["qcov"],
                result["tcov"],
                str(result["meets"]).lower(),
                result["search"],
                len(seen),
                min(v[0] for v in seen),
                max(v[0] for v in seen),
                min(v[1] for v in seen),
                max(v[1] for v in seen),
                min(v[2] for v in seen),
                max(v[2] for v in seen),
                str(result["sensitive"]).lower(),
                *result["old"],
                str(result["old_meets"]).lower(),
                result["qcov"] if reverse else result["tcov"],
            ]
            log.write("\t".join(str(x) for x in record) + "\n")
            summary["pairs"] += 1
            summary["pairs_meeting_thresholds"] += result["meets"]
            summary["pairs_with_trimmed_columns"] += trimmed > 0
            summary["order_sensitive_pairs"] += result["sensitive"]
            if result["sensitive"] and reversed_outcomes is not None:
                reversed_outcomes[(qname, tname)] = reversed_values(result)
            summary["order_search"][result["search"]] = summary["order_search"].get(result["search"], 0) + 1
            summary["pairs_meeting_thresholds_checkv_anicalc"] += result["old_meets"]
            summary["pairs_whose_outcome_differs_from_checkv_anicalc"] += (
                result["old_meets"] != result["meets"]
            )
    return {(q, t) for q, t in reverse_passing if (t, q) not in forward_passing}


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("-i", dest="input", required=True, help="BLAST tabular alignments (.gz allowed)")
    p.add_argument("-o", dest="output", required=True, help="ANI table for aniclust")
    p.add_argument("--audit", required=True, help="per-pair audit table")
    p.add_argument("--min-ani", type=float, required=True, help="aniclust --min_ani")
    p.add_argument("--min-tcov", type=float, required=True, help="aniclust --min_tcov")
    p.add_argument("--min-qcov", type=float, required=True, help="aniclust --min_qcov")
    p.add_argument(
        "--columns",
        help='names of the columns of an input without a header line, e.g. "std qlen slen btop"',
    )
    p.add_argument("--summary", help="write the run's counts as JSON here")
    a = p.parse_args()
    summary = compute(a.input, a.output, a.audit, a.min_ani, a.min_qcov, a.min_tcov, a.columns)
    text = json.dumps(summary, indent=2, sort_keys=True) + "\n"
    if a.summary:
        Path(a.summary).write_text(text)
    print(text, end="")


if __name__ == "__main__":
    main()
