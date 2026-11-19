"""IMG/VR identity counts each query and each target base once when the search wrote btop (decision B4-D15).

New IMG/VR searches write a header line and BLAST's ``btop``; result_summary expands each HSP into
alignment columns with the vOTU catalog's method (``catalogs/pair_ani.py``, audit V03: HSPs by bitscore,
length, qstart, sstart; a column counts only when neither its query nor its target base was counted
before). A stored search without ``btop`` (runs before this change, reused by ``extend``) keeps the
query-side rule of audit V13 and says so in ``imgvr_identity_method``.

The rows are synthetic: each is built from a btop string and its other columns are derived from it as
BLAST derives them. One opt-in test runs real BLAST+ when ``blastn`` and ``makeblastdb`` are on PATH.
"""

import csv
import json
import os
import random
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from tables import source_functions as source  # noqa: E402

RUN_TOOL = ROOT / "workflow/scripts/annotation/run_tool.py"
SUMMARY = ROOT / "workflow/scripts/summary/build.py"
# The IMG/VR search's fields: the first 14 are what runs before B4-D15 wrote, without a header line.
FIELDS = "qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen btop".split()


def hsp(subject, qstart, sstart, btop, bitscore, qlen=1000, slen=2000, query="v1"):
    """An IMG/VR BLAST row whose columns agree with ``btop`` (plus strand)."""
    kinds = []
    for token in re.findall(r"[0-9]+|[^0-9][^0-9]", btop):
        if token.isdigit():
            kinds += ["match"] * int(token)
        else:
            kinds.append(
                "target_only" if token[0] == "-" else "query_only" if token[1] == "-" else "mismatch"
            )
    length, identical = len(kinds), kinds.count("match")
    qspan = length - kinds.count("target_only")
    tspan = length - kinds.count("query_only")
    return dict(
        qseqid=query,
        sseqid=subject,
        pident=f"{100 * identical / length:.3f}",
        length=length,
        mismatch=kinds.count("mismatch"),
        gapopen=0,
        qstart=qstart,
        qend=qstart + qspan - 1,
        sstart=sstart,
        send=sstart + tspan - 1,
        evalue="1e-50",
        bitscore=bitscore,
        qlen=qlen,
        slen=slen,
        btop=btop,
    )


def every(n, total, mismatch="AC"):
    """btop of ``total`` columns with a mismatch as every ``n``-th column."""
    return (str(n - 1) + mismatch) * (total // n) + (str(total % n) if total % n else "")


def table(path, rows, fields=FIELDS, header=True):
    lines = (["\t".join(fields)] if header else []) + ["\t".join(str(r[f]) for f in fields) for r in rows]
    path.write_text("".join(line + "\n" for line in lines))
    return path


def target_overlap():
    """Query 1..800 on subject 1..800 at 94%; query 801..1000 (a copy of the subject's start) on subject
    1..200 again at 99%. The query bases are all different; subject 1..200 is aligned twice."""
    first = hsp("UVIG_A|x", 1, 1, ("15AC" * 48) + "32", 1300)
    second = hsp("UVIG_A|x", 801, 1, every(100, 200), 360)
    assert (first["length"], first["pident"], second["pident"]) == (800, "94.000", "99.000")
    return [first, second]


def test_target_bases_used_twice_count_once_with_btop(tmp_path):
    first, second = target_overlap()
    hit = source.best_imgvr_hits(table(tmp_path / "new.tsv", [first, second]))["v1"]
    # The second HSP's columns all sit on subject bases the first one counted: identity 94, not 95.
    assert hit["imgvr_pident"] == 94.0
    assert hit["imgvr_identity_method"] == "unique_columns"
    assert (hit["imgvr_qcov"], hit["imgvr_scov"]) == (1.0, 800 / 2000)  # merged spans, unchanged
    assert hit["imgvr_best_target_qualifies"] == "false"
    # The same search without btop and without a header line (written before B4-D15): today's value.
    stored = table(tmp_path / "old.tsv", [first, second], FIELDS[:14], header=False)
    old = source.best_imgvr_hits(stored)["v1"]
    assert old["imgvr_pident"] == (94 * 800 + 99 * 200) / 1000 == 95.0
    assert old["imgvr_identity_method"] == "query_side_bases"
    assert old["imgvr_best_target_qualifies"] == "true"


def test_query_bases_and_duplicates_count_once_as_before(tmp_path):
    first = hsp("UVIG_A|x", 1, 1, "500", 900)
    second = hsp("UVIG_A|x", 451, 501, every(25, 450), 800)  # query 451..900, overlapping by 50
    new = source.best_imgvr_hits(table(tmp_path / "new.tsv", [first, second, first]))["v1"]
    old = source.best_imgvr_hits(
        table(tmp_path / "old.tsv", [first, second, first], FIELDS[:14], header=False)
    )
    # Query 451..500 is counted with the first HSP in both rules; the duplicate line changes nothing.
    assert new["imgvr_pident"] == pytest.approx(100 * (500 + 400 - 16) / 900)
    assert old["v1"]["imgvr_pident"] == pytest.approx((100 * 500 + 96 * 400) / 900)
    assert new["imgvr_qcov"] == old["v1"]["imgvr_qcov"] == 0.9


def test_columns_are_found_by_name(tmp_path):
    first, second = target_overlap()
    shuffled = ["btop", *reversed(FIELDS[:14])]
    hit = source.best_imgvr_hits(table(tmp_path / "shuffled.tsv", [first, second], shuffled))["v1"]
    assert (hit["imgvr_uvig"], hit["imgvr_pident"], hit["imgvr_identity_method"]) == (
        "UVIG_A",
        94.0,
        "unique_columns",
    )
    # A header without btop is read by name too, with the query-side rule.
    hit = source.best_imgvr_hits(table(tmp_path / "named.tsv", [first, second], FIELDS[:14]))["v1"]
    assert (hit["imgvr_pident"], hit["imgvr_identity_method"]) == (95.0, "query_side_bases")
    # A btop that disagrees with its row is an error, not a silently different identity.
    broken = dict(first, pident="95.000")
    with pytest.raises(ValueError, match="btop disagrees"):
        source.best_imgvr_hits(table(tmp_path / "broken.tsv", [broken]))
    (tmp_path / "short.tsv").write_text("\t".join(FIELDS) + "\nv1\tu|x\t99\n")
    with pytest.raises(ValueError, match="columns, the header names"):
        source.best_imgvr_hits(tmp_path / "short.tsv")


def summary(tmp_path, imgvr):
    (tmp_path / "catalog.fna").write_text(">v1\n" + "A" * 1000 + "\n")
    (tmp_path / "meta.tsv").write_text("UVIG\tTaxonomic classification\nUVIG_A\tr__R;c__C;f__F\n")
    files = {"imgvr": str(imgvr), "imgvr_metadata": str(tmp_path / "meta.tsv")}
    out = tmp_path / "out"
    result = subprocess.run(
        [
            sys.executable,
            SUMMARY,
            "--catalog",
            tmp_path / "catalog.fna",
            "--sources",
            json.dumps(files),
            "--out",
            out,
        ],
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stderr
    with (out / "annotation.tsv").open() as handle:
        return next(csv.DictReader(handle, delimiter="\t"))


def test_a_stored_search_without_btop_is_still_read_and_labelled(tmp_path):
    first, second = target_overlap()
    (tmp_path / "old").mkdir()
    (tmp_path / "new").mkdir()
    # result_summary.imports.imgvr of an extend run names the earlier run's native.tsv: no header, 14 columns.
    old = summary(
        tmp_path / "old", table(tmp_path / "old/native.tsv", [first, second], FIELDS[:14], header=False)
    )
    new = summary(tmp_path / "new", table(tmp_path / "new/native.tsv", [first, second]))
    assert (old["imgvr_pident"], old["imgvr_identity_method"], old["consensus_source"]) == (
        "95.0",
        "query_side_bases",
        "IMGVR_strict",
    )
    assert (new["imgvr_pident"], new["imgvr_identity_method"], new["consensus_source"]) == (
        "94.0",
        "unique_columns",
        "unclassified",
    )


def run_imgvr(tmp_path, catalog, database, prefix="IMGVR_all_nucleotides"):
    out = tmp_path / "result"
    settings = {"imgvr_index_prefix": prefix, "imgvr_max_targets": 10, "imgvr_evalue": 1e-5}
    subprocess.run(
        [
            sys.executable,
            RUN_TOOL,
            "--tool",
            "imgvr",
            "--input",
            catalog,
            "--database",
            database,
            "--output",
            out,
            "--work",
            tmp_path / "work",
            "--log",
            tmp_path / "log",
            "--settings",
            json.dumps(settings),
        ],
        check=True,
    )
    return out


def test_new_searches_ask_blast_for_btop_and_name_the_columns(tmp_path, monkeypatch):
    """run_tool.py with a stand-in blastn that records its arguments and writes one headerless row."""
    db = tmp_path / "db"
    db.mkdir()
    for suffix in ("nhr", "nin", "nsq"):
        (db / f"IMGVR_all_nucleotides.{suffix}").write_text("x")
    row = hsp("UVIG_A|x", 1, 1, "4", 7, qlen=4, slen=4)
    line = "\t".join(str(row[f]) for f in FIELDS) + "\n"
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    (bin_dir / "blastn").write_text(
        "#!/usr/bin/env python3\n"
        "import json, sys\n"
        "args = sys.argv[1:]\n"
        f"open({str(tmp_path / 'args.json')!r}, 'w').write(json.dumps(args))\n"
        f"open(args[args.index('-out') + 1], 'w').write({line!r})\n"
    )
    (bin_dir / "blastn").chmod(0o755)
    (tmp_path / "catalog.fna").write_text(">v1\nACGT\n")
    monkeypatch.setenv("PATH", f"{bin_dir}:{os.environ['PATH']}")
    out = run_imgvr(tmp_path, tmp_path / "catalog.fna", db)
    args = json.loads((tmp_path / "args.json").read_text())
    assert args[args.index("-outfmt") + 1] == "6 " + " ".join(FIELDS)
    lines = (out / "native.tsv").read_text().splitlines()
    assert lines[0].split("\t") == FIELDS and lines[1].split("\t")[-1] == "4"
    evidence = list(csv.DictReader((out / "evidence.tsv").open(), delimiter="\t"))
    assert "btop" not in json.loads(evidence[0]["evidence_json"])  # the alignment string stays in native.tsv
    assert source.best_imgvr_hits(out / "native.tsv")["v1"]["imgvr_identity_method"] == "unique_columns"


BLASTN, MAKEBLASTDB = shutil.which("blastn"), shutil.which("makeblastdb")


@pytest.mark.skipif(not (BLASTN and MAKEBLASTDB), reason="BLAST+ is not on PATH (opt-in real-tool test)")
def test_real_blast_counts_a_repeated_target_region_once(tmp_path):
    """Real blastn: query = X + X[:500] diverged; subject = X + Z. Both query copies hit subject 1..500."""
    rng = random.Random(7)

    def rnd(n):
        return "".join(rng.choice("ACGT") for _ in range(n))

    swap = {"A": "C", "C": "G", "G": "T", "T": "A"}
    x, z = rnd(1000), rnd(1000)
    copy = "".join(swap[c] if i % 40 == 20 else c for i, c in enumerate(x[:500]))
    (tmp_path / "catalog.fna").write_text(f">v1\n{x + copy}\n")
    db = tmp_path / "db"
    db.mkdir()
    (tmp_path / "imgvr.fna").write_text(f">UVIG_A|meta\n{x + z}\n>UVIG_B|meta\n{rnd(1500)}\n")
    subprocess.run(
        [MAKEBLASTDB, "-in", tmp_path / "imgvr.fna", "-dbtype", "nucl", "-out", db / "IMGVR_all_nucleotides"],
        check=True,
        capture_output=True,
    )
    out = run_imgvr(tmp_path, tmp_path / "catalog.fna", db)
    rows, has_btop = source.imgvr_rows(out / "native.tsv")
    assert has_btop and {r["sseqid"] for r in rows} == {"UVIG_A|meta"}
    hit = source.best_imgvr_hits(out / "native.tsv")["v1"]
    assert hit["imgvr_identity_method"] == "unique_columns"
    # Every counted column is on subject 1..1000, which the identical 1000 bp HSP covers first.
    assert hit["imgvr_pident"] == 100.0
    assert hit["imgvr_qcov"] == 1.0
    # The query-side rule counts the diverged copy as well (its 500 query bases are new).
    legacy = table(tmp_path / "legacy.tsv", rows, FIELDS[:14], header=False)
    old = source.best_imgvr_hits(legacy)["v1"]
    copy_identity = float(next(r["pident"] for r in rows if int(r["qstart"]) > 1000))
    assert copy_identity < 100
    assert old["imgvr_pident"] == pytest.approx((100 * 1000 + copy_identity * 500) / 1500)


def test_methods_text_names_btop_and_both_rules():
    from control.config import load_module_defaults
    from control.methods import paragraph

    defaults = load_module_defaults(ROOT)
    annotation = dict(defaults["viral_annotation"], tools={"imgvr": True})
    assert "btop" in paragraph("viral_annotation", annotation, {})
    text = paragraph("result_summary", defaults["result_summary"], {})
    assert "neither its query nor its subject base had been counted" in text
    assert "stored IMG/VR search without btop" in text
