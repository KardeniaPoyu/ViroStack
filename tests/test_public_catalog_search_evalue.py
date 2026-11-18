"""Audit V16: the public-catalog BLAST command and the search-to-summary E-value check.

* ``search`` passed ``-max_hsps 0``. BLAST+ declares ``-max_hsps`` with
  ``CArgAllowValuesGreaterThanOrEqual(1)`` (``blast_args.cpp``), so blastn refuses 0; left unset,
  BLAST keeps every HSP (its internal ``hsp_num_max`` of 0 means no limit), which the all-HSP
  comparison needs. The option is now omitted.
* ``compare`` checked the stored search's E-value the wrong way round. A search run at E-value S
  holds every hit with E <= S, so it serves a summary at E-value T exactly when S >= T: a 1e-4
  search serves a 1e-5 summary (the summary drops the hits between them), a 1e-10 search lacks
  hits a 1e-5 summary needs, equal values serve.

The fake blastn and makeblastdb below stand in for BLAST+; blastn refuses ``-max_hsps`` < 1 as the
real one does. No real BLAST is run here.
"""

import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "workflow/scripts/comparison/public_catalog.py"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rows(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def hsp(query, reference, start, end, evalue):
    length = end - start + 1
    return (
        f"{query}\t{reference}\t99\t{length}\t0\t0\t{start}\t{end}\t{start}\t{end}\t{evalue}\t90\t100\t100\n"
    )


FAKE_BLASTN = """#!{python}
import pathlib, sys
argv = sys.argv[1:]
if argv == ["-version"]:
    print("blastn: 2.16.0+ (fixture)")
    sys.exit(0)
pathlib.Path({log!r}).write_text("\\n".join(argv) + "\\n")
if "-max_hsps" in argv:
    value = argv[argv.index("-max_hsps") + 1]
    if int(value) < 1:
        # blast_args.cpp: SetConstraint(kArgMaxHSPsPerSubject, new CArgAllowValuesGreaterThanOrEqual(1))
        sys.stderr.write('BLAST query/options error: Argument "max_hsps". Illegal value, expected >=1\\n')
        sys.exit(1)
pathlib.Path(argv[argv.index("-out") + 1]).write_text(pathlib.Path({hits!r}).read_text())
"""

FAKE_MAKEBLASTDB = """#!{python}
import pathlib, sys
argv = sys.argv[1:]
pathlib.Path(argv[argv.index("-out") + 1] + ".nsq").write_text("fixture\\n")
"""


def fake_blast(tmp_path, hits):
    binary = tmp_path / "bin"
    binary.mkdir()
    log = tmp_path / "blastn_argv.txt"
    source = tmp_path / "fixture_hits.tsv"
    source.write_text(hits)
    for name, text in (
        ("blastn", FAKE_BLASTN.format(python=sys.executable, log=str(log), hits=str(source))),
        ("makeblastdb", FAKE_MAKEBLASTDB.format(python=sys.executable)),
    ):
        (binary / name).write_text(text)
        (binary / name).chmod(0o755)
    return binary, log


def test_search_omits_max_hsps_and_keeps_every_hsp(tmp_path):
    query = tmp_path / "query.fa"
    ref = tmp_path / "ref.fa"
    query.write_text(">q1\n" + "A" * 100 + "\n")
    ref.write_text(">r1\n" + "A" * 100 + "\n")
    # two HSPs of one query/subject pair: an all-HSP search must keep both
    binary, log = fake_blast(tmp_path, hsp("q1", "r1", 1, 40, "1e-20") + hsp("q1", "r1", 51, 90, "1e-15"))
    out = tmp_path / "search"
    result = subprocess.run(
        [sys.executable, str(SCRIPT), "search", "--query", str(query), "--reference", str(ref)]
        + ["--catalog", "public", "--version", "v1", "--threads", "1", "--evalue", "1e-05"]
        + ["--outdir", str(out)],
        capture_output=True,
        text=True,
        env={**os.environ, "PATH": f"{binary}{os.pathsep}{os.environ['PATH']}"},
    )
    assert result.returncode == 0, result.stderr + (out / "blast.log").read_text()
    argv = log.read_text().splitlines()
    assert "-max_hsps" not in argv
    assert argv[argv.index("-evalue") + 1] == "1e-05"
    assert argv[argv.index("-max_target_seqs") + 1] == "1"
    recorded = json.loads((out / "provenance.json").read_text())["parameters"]["argv"]
    assert "-max_hsps" not in recorded and recorded[1:] == argv
    receipt = rows(out / "catalog.tsv")
    assert [(r["search_status"], float(r["search_evalue"])) for r in receipt] == [("completed", 1e-5)]
    assert len((out / "all_hsps.tsv").read_text().splitlines()) == 2


def compare(tmp_path, search_evalue, summary_evalue="1e-05"):
    query = tmp_path / "query.fa"
    ref = tmp_path / "ref.fa"
    blast = tmp_path / "hits.tsv"
    manifest = tmp_path / "catalogs.tsv"
    query.write_text("".join(f">{q}\n" + "A" * 100 + "\n" for q in ("q1", "q2")))
    ref.write_text(">r1\n" + "A" * 100 + "\n")
    # q1 matches at 1e-20; q2's only HSP (5e-5) lies between a 1e-5 summary and a 1e-4 search
    blast.write_text(hsp("q1", "r1", 1, 100, "1e-20") + hsp("q2", "r1", 1, 100, "5e-05"))
    manifest.write_text(
        "catalog\tversion\treference_fasta\tblast\tquery_sha256\treference_sha256\tsearch_evalue\tsearch_status\n"
        f"public\tv1\t{ref}\t{blast}\t{sha(query)}\t{sha(ref)}\t{search_evalue}\tcompleted\n"
    )
    out = tmp_path / "out"
    result = subprocess.run(
        [sys.executable, str(SCRIPT), "compare", "--query", str(query), "--catalogs", str(manifest)]
        + ["--outdir", str(out), "--evalue", summary_evalue],
        capture_output=True,
        text=True,
    )
    return result, out


@pytest.mark.parametrize("search_evalue", ["0.0001", "1e-05"], ids=["more_permissive", "equal"])
def test_search_at_least_as_permissive_as_the_summary_is_reused(tmp_path, search_evalue):
    result, out = compare(tmp_path, search_evalue)
    assert result.returncode == 0, result.stderr
    status = {r["votu"]: r["status"] for r in rows(out / "public_catalog_overlap.tsv")}
    # the summary applies its own E-value: q2's 5e-5 HSP is not a hit at 1e-5
    assert status == {
        "q1": "known_species_like_under_threshold",
        "q2": "no_public_match_under_search_threshold",
    }
    assert json.loads((out / "provenance.json").read_text())["parameters"]["evalue"] == 1e-5


def test_search_more_restrictive_than_the_summary_is_rejected(tmp_path):
    result, out = compare(tmp_path, "1e-10")
    assert result.returncode != 0
    assert "more restrictive than the summary" in result.stderr
    assert not (out / "public_catalog_overlap.tsv").exists()
