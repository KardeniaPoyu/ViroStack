"""vOTU pair ANI counts every query and target base at most once (audit V03, goal B3-D1).

The alignment rows are synthetic: each is built from a BLAST trace-back (btop) string, and the other
columns (length, mismatch, pident, coordinates) are derived from it as BLAST derives them. One opt-in
test runs real BLAST+ when `blastn` and `makeblastdb` are on PATH.
"""

import importlib
import importlib.util
import json
import random
import re
import shutil
import subprocess
import sys
import types
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
CATALOGS = ROOT / "workflow/scripts/catalogs"
ANICALC = ROOT / "workflow/scripts/vendor/checkv/anicalc.py"
ANICLUST = ROOT / "workflow/scripts/vendor/checkv/aniclust.py"
BUILD = ROOT / "modules/viral_catalog/scripts/build_catalog.py"
sys.path.insert(0, str(CATALOGS))

# BLAST field names of the catalog search (`std`, qlen, slen, btop), in BLAST's output order.
FIELDS = [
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
    "qlen",
    "slen",
    "btop",
]
CHECKV_FIELDS = FIELDS[:14]  # `6 std qlen slen`, what the vendored anicalc reads by position


@pytest.fixture
def pa():
    return importlib.import_module("pair_ani")


def hsp(qname, tname, qstart, sstart, btop, qlen, slen, *, minus=False, bitscore=None, evalue="1e-30"):
    """A BLAST tabular row whose columns agree with ``btop`` (query base first, then target base)."""
    kinds = []
    for token in re.findall(r"[0-9]+|[^0-9][^0-9]", btop):
        if token.isdigit():
            kinds += ["match"] * int(token)
        else:
            kinds.append(
                "target_only" if token[0] == "-" else "query_only" if token[1] == "-" else "mismatch"
            )
    length = len(kinds)
    identical = kinds.count("match")
    mismatch = kinds.count("mismatch")
    gap = ("target_only", "query_only")
    gapopen = sum(1 for i, k in enumerate(kinds) if k in gap and (i == 0 or kinds[i - 1] != k))
    qspan = length - kinds.count("target_only")
    tspan = length - kinds.count("query_only")
    send = sstart - tspan + 1 if minus else sstart + tspan - 1
    if bitscore is None:
        bitscore = round(1.85 * identical - 2 * mismatch - 3 * (length - identical - mismatch), 1)
    return dict(
        qaccver=qname,
        saccver=tname,
        pident=f"{100 * identical / length:.3f}",
        length=length,
        mismatch=mismatch,
        gapopen=gapopen,
        qstart=qstart,
        qend=qstart + qspan - 1,
        sstart=sstart,
        send=send,
        evalue=evalue,
        bitscore=bitscore,
        qlen=qlen,
        slen=slen,
        btop=btop,
    )


def write_rows(path, rows, fields=FIELDS, header=True):
    lines = (["\t".join(fields)] if header else []) + ["\t".join(str(r[f]) for f in fields) for r in rows]
    path.write_text("".join(line + "\n" for line in lines))
    return path


def tsv(path):
    lines = path.read_text().splitlines()
    header = lines[0].split("\t")
    return [dict(zip(header, line.split("\t"))) for line in lines[1:]]


def run_pair_ani(pa, tmp_path, rows, min_ani=95, min_tcov=85, name="pairs"):
    table = write_rows(tmp_path / f"{name}.tsv", rows)
    summary = pa.compute(
        table, tmp_path / f"{name}.ani.tsv", tmp_path / f"{name}.audit.tsv", min_ani, 0, min_tcov
    )
    ani = {(r["qname"], r["tname"]): r for r in tsv(tmp_path / f"{name}.ani.tsv")}
    audit = {(r["qname"], r["tname"]): r for r in tsv(tmp_path / f"{name}.audit.tsv")}
    return ani, audit, summary


def missing_modules():
    missing = []
    for name in ("Bio", "numpy"):
        try:
            importlib.import_module(name)
        except ImportError:
            missing.append(name)
    return missing


@pytest.fixture
def anicalc(monkeypatch):
    """The vendored CheckV anicalc; it imports Biopython and numpy without using them."""
    for name in missing_modules():
        monkeypatch.setitem(sys.modules, name, types.ModuleType(name))
        if name == "Bio":
            seqio = types.ModuleType("Bio.SeqIO")
            monkeypatch.setitem(sys.modules, "Bio.SeqIO", seqio)
            sys.modules["Bio"].SeqIO = seqio
    spec = importlib.util.spec_from_file_location("vendored_anicalc", ANICALC)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture
def stub_path(tmp_path, monkeypatch):
    """PYTHONPATH that lets the vendored anicalc start in a subprocess without Biopython or numpy."""
    stubs = tmp_path / "stubs"
    for name in missing_modules():
        if name == "Bio":
            (stubs / "Bio").mkdir(parents=True)
            (stubs / "Bio/__init__.py").write_text("")
            (stubs / "Bio/SeqIO.py").write_text("")
        else:
            stubs.mkdir(exist_ok=True)
            (stubs / f"{name}.py").write_text("")
    if stubs.is_dir():
        monkeypatch.setenv("PYTHONPATH", str(stubs))
    return stubs


def old_values(anicalc, tmp_path, rows):
    """(pid, qcov, tcov) per pair by the vendored anicalc, from the `std qlen slen` columns."""
    path = write_rows(tmp_path / "old.tsv", rows, CHECKV_FIELDS, header=False)
    result = {}
    with path.open() as handle:
        for alns in anicalc.yield_alignment_blocks(handle):
            alns = anicalc.prune_alns(alns)
            if alns:
                key = (alns[0]["qname"], alns[0]["tname"])
                result[key] = (anicalc.compute_ani(alns), *anicalc.compute_cov(alns))
    return result


def fasta(path, lengths, seed=1):
    rng = random.Random(seed)
    path.write_text(
        "".join(f">{name}\n{''.join(rng.choice('ACGT') for _ in range(n))}\n" for name, n in lengths.items())
    )
    return path


def aniclust(tmp_path, lengths, ani, name="clusters"):
    """Clusters of the vendored aniclust at 95% ANI and 85% coverage of the shorter sequence."""
    out = tmp_path / f"{name}.tsv"
    subprocess.run(
        [
            sys.executable,
            ANICLUST,
            "--fna",
            fasta(tmp_path / f"{name}.fna", lengths),
            "--ani",
            ani,
            "--out",
            out,
            "--min_ani",
            "95",
            "--min_tcov",
            "85",
            "--min_qcov",
            "0",
        ],
        check=True,
        capture_output=True,
    )
    return {line.split("\t")[0]: set(line.rstrip("\n").split("\t")[1].split(",")) for line in out.open()}


# The audit toy case (V03): a longer sequence L holds the first 80 bp of the shorter S twice (a tandem
# duplicate), and S's last 20 bp align to L at 70% identity. Counting each base once gives 94.00%;
# anicalc weights the duplicated 80 bp twice and gives 96.67%, with S covered 100% either way.
TOY = [
    hsp("L", "S", 1, 1, "80", 180, 100, bitscore=148),
    hsp("L", "S", 81, 1, "80", 180, 100, bitscore=148),
    hsp("L", "S", 161, 81, "2AC2AG2AT2AC2AG2AT2", 180, 100, bitscore=12.4, evalue="1e-4"),
]


def test_audit_toy_case_counts_the_duplicated_bases_once(pa, anicalc, tmp_path):
    old = old_values(anicalc, tmp_path, TOY)[("L", "S")]
    assert old == (96.67, 100.0, 100.0)
    ani, audit, summary = run_pair_ani(pa, tmp_path, TOY)
    row = ani[("L", "S")]
    assert (row["num_alns"], row["pid"], row["qcov"], row["tcov"]) == ("2", "94.0", "55.56", "100.0")
    record = audit[("L", "S")]
    assert record["accepted_columns"] == "100" and record["identical_columns"] == "94"
    assert record["trimmed_columns"] == "80" and record["hsps"] == "3" and record["hsps_used"] == "2"
    assert record["meets_thresholds"] == "false"
    assert (record["checkv_anicalc_pid"], record["checkv_anicalc_meets_thresholds"]) == ("96.67", "true")
    assert summary["pairs_whose_outcome_differs_from_checkv_anicalc"] == 1
    # The edge S -> L exists only with the old weighting.
    lengths = {"L": 180, "S": 100}
    old_ani = tmp_path / "old_ani.tsv"
    old_ani.write_text("qname\ttname\tnum_alns\tpid\tqcov\ttcov\nL\tS\t3\t" + "\t".join(map(str, old)) + "\n")
    assert aniclust(tmp_path, lengths, old_ani, "old") == {"L": {"L", "S"}}
    assert aniclust(tmp_path, lengths, tmp_path / "pairs.ani.tsv", "new") == {"L": {"L"}, "S": {"S"}}


def test_result_does_not_depend_on_the_order_of_the_blast_rows(pa, tmp_path):
    reference = run_pair_ani(pa, tmp_path, TOY, name="forward")[:2]
    for seed in range(4):
        rows = list(TOY)
        random.Random(seed).shuffle(rows)
        assert run_pair_ani(pa, tmp_path, rows, name=f"shuffled{seed}")[:2] == reference


def test_fully_duplicated_hsp_is_counted_once(pa, anicalc, tmp_path):
    rows = [
        hsp("Q", "T", 1, 1, "60", 200, 100),
        hsp("Q", "T", 1, 1, "60", 200, 100),
        hsp("Q", "T", 61, 61, "9AC9AC9AC9AC", 200, 100),
    ]
    assert old_values(anicalc, tmp_path, rows)[("Q", "T")] == (97.5, 50.0, 100.0)
    ani, audit, _ = run_pair_ani(pa, tmp_path, rows)
    assert (ani[("Q", "T")]["num_alns"], ani[("Q", "T")]["pid"]) == ("2", "96.0")
    assert (ani[("Q", "T")]["qcov"], ani[("Q", "T")]["tcov"]) == ("50.0", "100.0")
    assert audit[("Q", "T")]["trimmed_columns"] == "60"


def test_adjacent_hsps_overlapping_by_a_few_bases_count_the_overlap_once(pa, anicalc, tmp_path):
    rows = [
        hsp("Q", "T", 1, 1, "520", 1000, 1000),
        hsp("Q", "T", 511, 511, "480" + "AC" * 10, 1000, 1000),
    ]
    assert old_values(anicalc, tmp_path, rows)[("Q", "T")] == (99.01, 100.0, 100.0)
    ani, audit, _ = run_pair_ani(pa, tmp_path, rows)
    assert (ani[("Q", "T")]["pid"], ani[("Q", "T")]["qcov"], ani[("Q", "T")]["tcov"]) == (
        "99.0",
        "100.0",
        "100.0",
    )
    record = audit[("Q", "T")]
    assert (record["accepted_columns"], record["identical_columns"], record["trimmed_columns"]) == (
        "1000",
        "990",
        "10",
    )


def test_minus_strand_hsp_walks_the_target_downwards(pa, anicalc, tmp_path):
    # B's first 20 columns (query 101-120, target 120..101) hit target bases A used; its 5 mismatches
    # lie there. Walking the target upwards would trim B's last 20 columns instead and keep them.
    rows = [
        hsp("Q", "T", 1, 200, "100", 300, 200, minus=True),
        hsp("Q", "T", 101, 120, "AC" * 5 + "45", 300, 200, minus=True),
    ]
    assert rows[1]["send"] == 71
    assert old_values(anicalc, tmp_path, rows)[("Q", "T")] == (96.67, 50.0, 65.0)
    ani, audit, _ = run_pair_ani(pa, tmp_path, rows)
    assert (ani[("Q", "T")]["pid"], ani[("Q", "T")]["qcov"], ani[("Q", "T")]["tcov"]) == (
        "100.0",
        "43.33",
        "65.0",
    )
    record = audit[("Q", "T")]
    assert (record["query_positions"], record["target_positions"], record["trimmed_columns"]) == (
        "130",
        "130",
        "20",
    )


def test_gap_columns_count_in_the_identity_and_occupy_one_sequence(pa, anicalc, tmp_path):
    rows = [
        # 102 columns: one base only in the query (A-), one only in the target (-G); 100 identical.
        hsp("Q", "T", 1, 1, "50A-30-G20", 200, 150),
        # Target 90-101 was used by the first HSP; its query-only column C- at query 113 is free.
        hsp("Q", "T", 102, 90, "5-T6C-40", 200, 150),
    ]
    assert (rows[0]["qend"], rows[0]["send"], rows[1]["qend"], rows[1]["send"]) == (101, 101, 153, 141)
    assert old_values(anicalc, tmp_path, rows)[("Q", "T")] == (97.42, 76.5, 94.0)
    ani, audit, _ = run_pair_ani(pa, tmp_path, rows)
    assert (ani[("Q", "T")]["pid"], ani[("Q", "T")]["qcov"], ani[("Q", "T")]["tcov"]) == (
        "97.9",
        "71.0",
        "94.0",
    )
    record = audit[("Q", "T")]
    assert (record["accepted_columns"], record["identical_columns"], record["accepted_gap_columns"]) == (
        "143",
        "140",
        "3",
    )
    assert (record["query_positions"], record["target_positions"]) == ("142", "141")


def test_a_gap_column_is_judged_by_its_one_position_even_inside_a_trimmed_hsp(pa, tmp_path):
    # The rule as decided (B3-D1): a column is accepted when neither of its positions was used. The
    # second HSP repeats every query base of the first, so its aligned columns are trimmed; its one
    # target-only column (-A, target 171) has no query position and an unused target position.
    rows = [
        hsp("Q", "T", 1, 1, "100", 100, 250),
        hsp("Q", "T", 1, 121, "50-A50", 100, 250),
    ]
    ani, audit, _ = run_pair_ani(pa, tmp_path, rows)
    assert (ani[("Q", "T")]["num_alns"], ani[("Q", "T")]["pid"], ani[("Q", "T")]["tcov"]) == (
        "2",
        "99.01",
        "40.4",
    )
    assert (audit[("Q", "T")]["accepted_gap_columns"], audit[("Q", "T")]["trimmed_columns"]) == ("1", "100")


def test_thresholds_are_inclusive_at_95_00_and_85_00(pa, tmp_path):
    # aniclust drops an edge when ani < min_ani or tcov < min_tcov, so exactly 95.00 and 85.00 pass.
    big = 30000
    members = {
        "ani_95_00": (100, "AC" * 5 + "95"),
        "ani_94_99": (10000, "AC" * 501 + "9499"),
        # 94.996% is written as 95.0, as anicalc wrote it (two decimals), so it passes.
        "ani_94_996": (25000, "AC" * 1251 + "23749"),
        "cov_85_00": (100, "85"),
        "cov_84_99": (10000, "8499"),
    }
    rows = [hsp("B", name, 1, 1, btop, big, length) for name, (length, btop) in members.items()]
    ani, audit, _ = run_pair_ani(pa, tmp_path, rows)
    assert {name: (ani[("B", name)]["pid"], ani[("B", name)]["tcov"]) for name in members} == {
        "ani_95_00": ("95.0", "100.0"),
        "ani_94_99": ("94.99", "100.0"),
        "ani_94_996": ("95.0", "100.0"),
        "cov_85_00": ("100.0", "85.0"),
        "cov_84_99": ("100.0", "84.99"),
    }
    assert {name for name in members if audit[("B", name)]["meets_thresholds"] == "true"} == {
        "ani_95_00",
        "ani_94_996",
        "cov_85_00",
    }
    lengths = {"B": big, **{name: length for name, (length, _) in members.items()}}
    clusters = aniclust(tmp_path, lengths, tmp_path / "pairs.ani.tsv")
    assert clusters["B"] == {"B", "ani_95_00", "ani_94_996", "cov_85_00"}
    assert clusters["ani_94_99"] == {"ani_94_99"} and clusters["cov_84_99"] == {"cov_84_99"}


def test_a_pair_whose_outcome_depends_on_the_hsp_order_is_flagged(pa, anicalc, tmp_path):
    # A (60 identical columns) outscores B (70 columns, 63 identical, its 7 mismatches where it
    # overlaps A on the target). Bitscore first: A, then B's clean 40 columns: 100.00%. Length
    # first: B, then A's free 30 columns: 93.00%. Coverage of T is 100% either way.
    rows = [
        hsp("L", "T", 1, 1, "60", 200, 100, bitscore=111),
        hsp("L", "T", 101, 31, "3AC" * 7 + "42", 200, 100, bitscore=95),
    ]
    assert old_values(anicalc, tmp_path, rows)[("L", "T")] == (94.62, 65.0, 100.0)
    ani, audit, summary = run_pair_ani(pa, tmp_path, rows)
    assert (ani[("L", "T")]["pid"], ani[("L", "T")]["tcov"]) == ("100.0", "100.0")
    record = audit[("L", "T")]
    assert record["meets_thresholds"] == "true" and record["order_sensitive"] == "true"
    assert (record["order_search"], record["orders_checked"]) == ("all_permutations", "2")
    assert (record["pid_min"], record["pid_max"]) == ("93.0", "100.0")
    assert summary["order_sensitive_pairs"] == 1


def test_order_search_is_bounded_and_skipped_where_no_order_can_matter(pa, tmp_path):
    rows = [
        # Six HSPs over the same 50 bases: more than PERMUTATION_LIMIT, so only fixed alternatives.
        *[hsp("A", "B", 1, 1, "50", 50, 50, bitscore=90 + i) for i in range(6)],
        # Overlapping HSPs that cover 60% of the target at most: no order reaches 85%.
        hsp("C", "D", 1, 1, "40", 100, 100),
        hsp("C", "D", 41, 21, "40", 100, 100),
        # Two HSPs that share no base: nothing is trimmed.
        hsp("E", "F", 1, 1, "40", 100, 100),
        hsp("E", "F", 51, 51, "40", 100, 100),
    ]
    _, audit, summary = run_pair_ani(pa, tmp_path, rows)
    assert pa.PERMUTATION_LIMIT == 5
    assert audit[("A", "B")]["order_search"] == "fixed_alternatives"
    assert int(audit[("A", "B")]["orders_checked"]) <= 3
    assert (audit[("C", "D")]["order_search"], audit[("C", "D")]["orders_checked"]) == (
        "cannot_meet_coverage",
        "1",
    )
    assert audit[("C", "D")]["checkv_anicalc_tcov"] == "60.0"
    assert (audit[("E", "F")]["order_search"], audit[("E", "F")]["trimmed_columns"]) == (
        "no_trimmed_columns",
        "0",
    )
    assert summary["order_search"] == {
        "fixed_alternatives": 1,
        "cannot_meet_coverage": 1,
        "no_trimmed_columns": 1,
    }


def reference_accept(rows, qlen, tlen):
    """Column by column, straight from the decision text: the reference for the run-level code."""
    used_q, used_t = set(), set()
    accepted = identical = 0
    for row in rows:
        q, t = row["qstart"], row["sstart"]
        step = -1 if row["send"] < row["sstart"] else 1
        for token in re.findall(r"[0-9]+|[^0-9][^0-9]", row["btop"]):
            columns = [("=", "=")] * int(token) if token.isdigit() else [(token[0], token[1])]
            for a, b in columns:
                free_q = a == "-" or q not in used_q
                free_t = b == "-" or t not in used_t
                if free_q and free_t:
                    used_q.update([q] if a != "-" else [])
                    used_t.update([t] if b != "-" else [])
                    accepted += 1
                    identical += a == "="
                q += a != "-"
                t += step * (b != "-")
    return accepted, identical, len(used_q), len(used_t)


def test_run_level_acceptance_equals_a_column_by_column_reference(pa):
    rng = random.Random(11)
    for _ in range(300):
        qlen, tlen = rng.randint(60, 160), rng.randint(60, 160)
        rows = []
        for _ in range(rng.randint(1, 5)):
            tokens, qspan, tspan = [], 0, 0
            for _ in range(rng.randint(1, 6)):
                if rng.random() < 0.5:
                    n = rng.randint(1, 12)
                    if tokens and tokens[-1].isdigit():
                        tokens[-1] = str(int(tokens[-1]) + n)
                    else:
                        tokens.append(str(n))
                    qspan, tspan = qspan + n, tspan + n
                else:
                    pair = rng.choice(["AC", "GT", "-A", "-C", "A-", "T-"])
                    tokens.append(pair)
                    qspan += pair[0] != "-"
                    tspan += pair[1] != "-"
            btop = "".join(tokens)
            if qspan == 0 or tspan == 0 or qspan > qlen or tspan > tlen:
                continue
            minus = rng.random() < 0.5
            qstart = rng.randint(1, qlen - qspan + 1)
            sstart = rng.randint(tspan, tlen) if minus else rng.randint(1, tlen - tspan + 1)
            rows.append(hsp("Q", "T", qstart, sstart, btop, qlen, tlen, minus=minus))
        if not rows:
            continue
        hsps = [pa.Hsp({k: str(v) for k, v in row.items()}, 1) for row in rows]
        got = pa.accept(hsps, qlen, tlen)
        assert (got["accepted"], got["identical"], got["query_positions"], got["target_positions"]) == (
            reference_accept(rows, qlen, tlen)
        )
        intervals = [h.target_interval() for h in hsps]
        brute = {
            i
            for i, a in enumerate(intervals)
            for j, b in enumerate(intervals)
            if i != j and a[0] <= b[1] and b[0] <= a[1]
        }
        assert pa.overlapping(intervals) == brute


def test_columns_are_read_by_name_and_a_wrong_table_is_refused(pa, tmp_path):
    reference = run_pair_ani(pa, tmp_path, TOY, name="canonical")[:2]
    shuffled = ["btop", "slen", "qlen", *reversed(FIELDS[:12])]
    table = write_rows(tmp_path / "shuffled.tsv", TOY, shuffled)
    pa.compute(table, tmp_path / "s.ani.tsv", tmp_path / "s.audit.tsv", 95, 0, 85)
    assert (tmp_path / "s.ani.tsv").read_text() == (tmp_path / "canonical.ani.tsv").read_text()
    assert reference[0][("L", "S")]["pid"] == "94.0"
    # A table without a header line is named with --columns (BLAST's `std` keyword expands).
    raw = write_rows(tmp_path / "raw.tsv", TOY, header=False)
    pa.compute(
        raw, tmp_path / "r.ani.tsv", tmp_path / "r.audit.tsv", 95, 0, 85, columns="6 std qlen slen btop"
    )
    assert (tmp_path / "r.ani.tsv").read_text() == (tmp_path / "canonical.ani.tsv").read_text()
    with pytest.raises(ValueError, match="lacks BLAST columns btop"):
        pa.compute(
            write_rows(tmp_path / "old.tsv", TOY, CHECKV_FIELDS), tmp_path / "x", tmp_path / "y", 95, 0, 85
        )
    broken = dict(TOY[0], length=81)
    with pytest.raises(ValueError, match="btop disagrees"):
        pa.compute(write_rows(tmp_path / "bad.tsv", [broken]), tmp_path / "x", tmp_path / "y", 95, 0, 85)
    apart = [TOY[0], hsp("L", "X", 1, 1, "50", 180, 50), TOY[1]]
    with pytest.raises(ValueError, match="not contiguous"):
        pa.compute(write_rows(tmp_path / "apart.tsv", apart), tmp_path / "x", tmp_path / "y", 95, 0, 85)


def test_catalog_search_asks_blast_for_btop(tmp_path, monkeypatch):
    spec = importlib.util.spec_from_file_location("catalog_for_btop", BUILD)
    catalog = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(catalog)
    (tmp_path / "all.fna").write_text(">a\nACGT\n")
    calls = []

    def fake_run(argv, log):
        calls.append([str(x) for x in argv])
        Path(argv[argv.index("-out") + 1]).write_text("")

    monkeypatch.setattr(catalog, "run", fake_run)
    catalog.shard_stage(
        tmp_path / "all.fna", tmp_path / "all.fna", tmp_path / "db", tmp_path / "o.tsv", 1, "log"
    )
    assert calls[0][calls[0].index("-outfmt") + 1] == "6 " + " ".join(FIELDS)


def finish(tmp_path, method, lengths, rows, tag):
    """`build_catalog.py --step finish` as the rule calls it, on one headerless BLAST shard."""
    allseq = fasta(tmp_path / f"{tag}.fna", lengths)
    shard = write_rows(tmp_path / f"{tag}.shard.tsv", rows, header=False)
    settings = {
        "query_shards": 1,
        "ani_percent": 95,
        "shorter_sequence_coverage_percent": 85,
        "ani_method": method,
        "anicalc_script": str(ANICALC),
        "aniclust_script": str(ANICLUST),
    }
    out = tmp_path / f"{tag}_results"
    result = subprocess.run(
        [
            sys.executable,
            BUILD,
            "--step",
            "finish",
            "--allseq",
            allseq,
            "--shards",
            shard,
            "--output",
            out,
            "--work",
            tmp_path / f"{tag}_work",
            "--log",
            tmp_path / f"{tag}.log",
            "--settings",
            json.dumps(settings),
        ],
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stderr + (tmp_path / f"{tag}.log").read_text()
    groups = {}
    for row in tsv(out / "membership.tsv"):
        groups.setdefault(row["representative_id"], set()).add(row["member_id"])
    return groups, json.loads((out / "status.json").read_text())


SELF = [hsp("L", "L", 1, 1, "180", 180, 180), hsp("S", "S", 1, 1, "100", 100, 100)]


def test_catalog_default_method_keeps_the_toy_pair_apart(tmp_path, stub_path):
    groups, status = finish(tmp_path, "unique_columns", {"L": 180, "S": 100}, [SELF[0], *TOY, SELF[1]], "new")
    assert groups == {"L": {"L"}, "S": {"S"}}
    assert (status["ani_method"], status["method"]) == (
        "unique_columns",
        "blast_megablast_unique_columns_ani",
    )
    assert status["blast_fields"] == FIELDS
    assert (
        status["pair_ani"]["pairs"] == 1
        and status["pair_ani"]["pairs_whose_outcome_differs_from_checkv_anicalc"] == 1
    )
    audit = tsv(Path(status["pair_ani"]["audit"]))
    assert [(r["qname"], r["tname"], r["pid"], r["trimmed_columns"]) for r in audit] == [
        ("L", "S", "94.0", "80")
    ]
    assert all(Path(path).name != "anicalc.py" for path in status["script_sha256"])


def test_catalog_checkv_anicalc_mode_reads_its_columns_by_name(tmp_path, stub_path):
    # The shard carries btop as its last column; anicalc must still get `std qlen slen`.
    groups, status = finish(tmp_path, "checkv_anicalc", {"L": 180, "S": 100}, [SELF[0], *TOY, SELF[1]], "old")
    assert groups == {"L": {"L", "S"}}
    assert (status["ani_method"], status["method"]) == ("checkv_anicalc", "blast_megablast_checkv_ani")
    work = Path(status["native_work"])
    assert tsv(work / "ani.tsv") == [
        {"qname": "L", "tname": "S", "num_alns": "3", "pid": "96.67", "qcov": "100.0", "tcov": "100.0"}
    ]
    assert "pair_ani" not in status


def test_rules_select_the_ani_method(tmp_path):
    from test_viral_dag import run_dag

    def plan(method, path):
        path.mkdir()
        params = {"ani_method": method, "query_shards": 1}
        return run_dag(path, {"viral_catalog": {"enabled": True, "parameters": params}}, candidates=True)

    def build_inputs(result):
        assert result.returncode == 0, result.stdout + result.stderr
        return result.stdout.split("rule build_viral_catalog:")[1].split("\n    output:")[0]

    default = build_inputs(plan("unique_columns", tmp_path / "a"))
    assert "vendor/checkv/aniclust.py" in default and "anicalc.py" not in default
    assert "vendor/checkv/anicalc.py" in build_inputs(plan("checkv_anicalc", tmp_path / "b"))
    wrong = plan("blast_weighted", tmp_path / "c")
    assert (
        wrong.returncode != 0
        and "ani_method must be unique_columns or checkv_anicalc" in wrong.stdout + wrong.stderr
    )


def test_methods_text_names_the_ani_method():
    sys.path.insert(0, str(ROOT / "workflow/scripts"))
    from control.config import load_module_defaults
    from control.methods import paragraph

    settings = load_module_defaults(ROOT)["viral_catalog"]
    assert settings["ani_method"] == "unique_columns"
    text = paragraph("viral_catalog", settings, {})
    assert "at most once" in text and "btop" in text and "anicalc" not in text
    assert "95% average nucleotide identity" in text and "85% of the shorter sequence" in text
    old = paragraph("viral_catalog", dict(settings, ani_method="checkv_anicalc"), {})
    assert "anicalc" in old and "weighted by HSP length" in old


BLASTN, MAKEBLASTDB = shutil.which("blastn"), shutil.which("makeblastdb")


@pytest.mark.skipif(not (BLASTN and MAKEBLASTDB), reason="BLAST+ is not on PATH (opt-in real-tool test)")
def test_real_blast_catalog_counts_a_tandem_duplicate_once(tmp_path, stub_path):
    """Real megablast: L = X + X + Y' (Y' 87.5% identical to Y), S = X + Y, R = S reversed with indels."""
    rng = random.Random(3)

    def rnd(n):
        return "".join(rng.choice("ACGT") for _ in range(n))

    def mutate(s, every, offset):
        swap = {"A": "C", "C": "G", "G": "T", "T": "A"}
        return "".join(swap[c] if i >= offset and (i - offset) % every == 0 else c for i, c in enumerate(s))

    x, y = rnd(1000), rnd(1000)
    s = x + y
    r = mutate(s, 50, 25)
    r = (r[:600] + "GATTACA" + r[600:1400] + r[1405:])[::-1].translate(str.maketrans("ACGT", "TGCA"))
    sequences = {"L": x + x + mutate(y, 8, 4), "S": s, "R": r, "U": rnd(1500)}
    allseq = tmp_path / "all.fna"
    allseq.write_text("".join(f">{k}\n{v}\n" for k, v in sequences.items()))
    log = tmp_path / "log"

    def step(*args):
        subprocess.run([sys.executable, BUILD, "--allseq", allseq, "--log", log, *args], check=True)

    step("--step", "database", "--output", tmp_path / "db")
    step(
        "--step",
        "shard",
        "--query",
        allseq,
        "--database",
        tmp_path / "db",
        "--output",
        tmp_path / "shard.tsv",
    )
    outcomes = {}
    for method in ("unique_columns", "checkv_anicalc"):
        settings = {
            "query_shards": 1,
            "ani_percent": 95,
            "shorter_sequence_coverage_percent": 85,
            "ani_method": method,
            "anicalc_script": str(ANICALC),
            "aniclust_script": str(ANICLUST),
        }
        out = tmp_path / method
        step(
            "--step",
            "finish",
            "--shards",
            tmp_path / "shard.tsv",
            "--output",
            out,
            "--work",
            tmp_path / f"{method}_work",
            "--settings",
            json.dumps(settings),
        )
        groups = {}
        for row in tsv(out / "membership.tsv"):
            groups.setdefault(row["representative_id"], set()).add(row["member_id"])
        outcomes[method] = (groups, json.loads((out / "status.json").read_text()))
    assert outcomes["checkv_anicalc"][0] == {"L": {"L", "S"}, "R": {"R"}, "U": {"U"}}
    assert outcomes["unique_columns"][0] == {"L": {"L"}, "R": {"R", "S"}, "U": {"U"}}
    audit = {
        (r["qname"], r["tname"]): r for r in tsv(Path(outcomes["unique_columns"][1]["pair_ani"]["audit"]))
    }
    assert (audit[("L", "S")]["pid"], audit[("L", "S")]["tcov"], audit[("L", "S")]["trimmed_columns"]) == (
        "93.75",
        "100.0",
        "1000",
    )
    assert audit[("L", "S")]["checkv_anicalc_pid"] == "95.83"
    # The minus-strand pair with an insertion and a deletion: every btop agreed with its row.
    assert int(audit[("R", "S")]["accepted_gap_columns"]) > 0 and audit[("R", "S")]["trimmed_columns"] == "0"
    # B4-D3: the audit is a catalog result, and the status says whether order-sensitive pairs matter.
    pair = outcomes["unique_columns"][1]["pair_ani"]
    assert Path(pair["audit"]) == tmp_path / "unique_columns" / "pair_ani_audit.tsv"
    check = pair["order_sensitive_clustering"]
    assert check["pairs"] == pair["order_sensitive_pairs"] and check["changes_clustering"] is False
