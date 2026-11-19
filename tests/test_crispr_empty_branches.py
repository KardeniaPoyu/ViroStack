"""De novo CRISPR through the formal script entry: legal empty and partial inputs finish with a state (audit V39).

``operations.py minced`` and ``spacer-match`` run as the rules call them, with stand-ins for MinCED and
BLAST+ on PATH. The ``makeblastdb`` stand-in refuses a file without sequence records, as BLAST+ does.

* spacers found, but virus detection or clustering legally produced an empty reference;
* no spacers at all;
* spacers and viruses, but no spacer meets the match rules (and the positive control: one does).
A missing reference file is still an error, not an empty one.
"""

import csv
import gzip
import json
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "workflow/scripts/extensions/operations.py"
HEADER = (
    "qseqid sseqid pident length mismatch gapopen qlen qstart qend sstart send evalue bitscore "
    "spacer_aligned_bases spacer_unaligned_bases gap_columns differences"
).split()
SPACER = "ACGTACGTACGTACGTACGTACGTACGTAC"

MINCED = """#!{python}
import os, sys
from pathlib import Path

args = sys.argv[1:]
report, gff = Path(args[-2]), Path(args[-1])
report.write_text("CRISPR report\\n")
gff.write_text("##gff-version 3\\n")
if os.environ.get("FAKE_SPACERS") == "1":
    Path(str(report)[: -len(".txt")] + "_spacers.fa").write_text(">c_1_1\\n{spacer}\\n")
"""

MAKEBLASTDB = """#!{python}
import sys
from pathlib import Path

source = Path(sys.argv[sys.argv.index("-in") + 1])
if not any(line.startswith(">") for line in source.read_text().splitlines()):
    sys.exit("BLAST Database creation error: Error: Mask... reference file is empty")
"""

BLASTN = """#!{python}
import os

if os.environ.get("FAKE_BLAST_HIT") == "1":
    print("\\t".join(["s1", "v1", "100", "30", "0", "0", "30", "1", "30", "1", "30", "1e-9", "60"]))
"""


def tools(tmp_path):
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    for name, body in (("minced", MINCED), ("makeblastdb", MAKEBLASTDB), ("blastn", BLASTN)):
        path = bin_dir / name
        path.write_text(body.format(python=sys.executable, spacer=SPACER))
        path.chmod(0o755)
    return {**os.environ, "PATH": f"{bin_dir}{os.pathsep}{os.environ['PATH']}"}


def operations(env, *args):
    return subprocess.run(
        [sys.executable, str(SCRIPT), *map(str, args)], capture_output=True, text=True, env=env
    )


def sample_spacers(tmp_path, env, with_spacers):
    contigs = tmp_path / "contigs.fna"
    contigs.write_text(">c\nACGT\n")
    out = tmp_path / "sample"
    env = {**env, "FAKE_SPACERS": "1" if with_spacers else "0"}
    result = operations(env, "minced", "--input", contigs, "--out", out, "--sample", "s", "--min-repeats", 3)
    assert result.returncode == 0, result.stdout + result.stderr
    return out / "spacers.fna"


def match(tmp_path, env, spacers, catalog):
    out = tmp_path / "shared"
    result = operations(
        env,
        "spacer-match",
        "--inputs",
        spacers,
        "--catalog",
        catalog,
        "--out",
        out,
        "--min-identity",
        95,
        "--max-mismatch",
        1,
        "--threads",
        1,
    )
    return out, result


def match_ok(tmp_path, env, spacers, catalog):
    out, result = match(tmp_path, env, spacers, catalog)
    assert result.returncode == 0, result.stdout + result.stderr
    return out


def table(path):
    with Path(path).open(newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        return next(reader), list(reader)


def record(out):
    return json.loads((out / "status.json").read_text())


def test_spacers_but_an_empty_reference_finish_as_empty_candidates(tmp_path):
    env = tools(tmp_path)
    spacers = sample_spacers(tmp_path, env, with_spacers=True)
    assert spacers.stat().st_size
    for body in ("", "\n"):  # an empty reference file, with or without a stray newline
        catalog = tmp_path / "catalog.fna"
        catalog.write_text(body)
        out = match_ok(tmp_path, env, spacers, catalog)
        status = record(out)
        assert status["state"] == "empty_candidates" and status["hits"] == 0
        assert "no virus sequence" in status["reason"]
        assert table(out / "hits.tsv") == (HEADER, [])


def test_no_spacers_finish_as_no_hits_without_blast(tmp_path):
    env = tools(tmp_path)
    spacers = sample_spacers(tmp_path, env, with_spacers=False)
    assert spacers.stat().st_size == 0
    catalog = tmp_path / "catalog.fna"
    catalog.write_text(">v1\n" + SPACER * 3 + "\n")
    out = match_ok(tmp_path, env, spacers, catalog)
    assert record(out)["state"] == "no_hits" and record(out)["status"] == "no_spacers_detected"
    assert table(out / "hits.tsv") == (HEADER, [])
    # No spacers and an empty reference: still only "no spacers".
    catalog.write_text("")
    out = match_ok(tmp_path, env, spacers, catalog)
    assert record(out)["status"] == "no_spacers_detected"


def test_viruses_but_no_match_finish_as_no_hits_and_a_match_completes(tmp_path):
    env = tools(tmp_path)
    spacers = sample_spacers(tmp_path, env, with_spacers=True)
    catalog = tmp_path / "catalog.fna"
    catalog.write_text(">v1\n" + SPACER * 3 + "\n")
    out = match_ok(tmp_path, env, spacers, catalog)
    assert record(out)["state"] == "no_hits" and record(out)["status"] == "no_matches"
    assert table(out / "hits.tsv") == (HEADER, [])
    # Positive control, the non-empty path: unchanged by the empty-reference branch.
    out = match_ok(tmp_path, {**env, "FAKE_BLAST_HIT": "1"}, spacers, catalog)
    assert record(out)["state"] == "completed" and record(out)["hits"] == 1
    header, rows = table(out / "hits.tsv")
    assert header == HEADER and [row[:3] for row in rows] == [["s1", "v1", "100"]]
    assert rows[0][13:] == ["30", "0", "0", "0"]


def test_a_missing_reference_file_is_still_an_error(tmp_path):
    env = tools(tmp_path)
    spacers = sample_spacers(tmp_path, env, with_spacers=True)
    out, result = match(tmp_path, env, spacers, tmp_path / "absent.fna")
    assert result.returncode != 0 and "absent.fna" in result.stdout + result.stderr
    assert not (out / "status.json").exists()


def test_a_gzip_reference_is_read_not_called_empty(tmp_path):
    """``init --catalog`` accepts a gzip catalog: its records count, and BLAST gets plain text."""
    env = tools(tmp_path)
    spacers = sample_spacers(tmp_path, env, with_spacers=True)
    catalog = tmp_path / "catalog.fna.gz"
    with gzip.open(catalog, "wt") as handle:
        handle.write(">v1\n" + SPACER * 3 + "\n")
    out = match_ok(tmp_path, {**env, "FAKE_BLAST_HIT": "1"}, spacers, catalog)
    assert record(out)["state"] == "completed" and record(out)["hits"] == 1
    with gzip.open(catalog, "wt") as handle:
        handle.write("")
    out = match_ok(tmp_path, env, spacers, catalog)
    assert record(out)["state"] == "empty_candidates"
