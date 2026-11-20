"""Functional screens state their thresholds, source columns and report terms per panel (audit V25).

Small examples with stand-in hmmsearch and diamond executables; the real tools are not run.
"""

import csv
import importlib.util
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "workflow/scripts"
spec = importlib.util.spec_from_file_location(
    "functional_summary_v25", SCRIPTS / "functional_summary/summarize.py"
)
summary = importlib.util.module_from_spec(spec)
spec.loader.exec_module(summary)

# hmmsearch --tblout row: 18 fixed fields and a description; dom=3, rep=2, inc=1.
TBLOUT = "prot_1 - PF00001_profile PF00001.22 1e-30 105.2 0.1 2e-20 70.0 0.0 1.2 3 0 0 3 3 2 1 description\n"


def read(path):
    with Path(path).open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def stand_in(bin_dir, name, body):
    bin_dir.mkdir(exist_ok=True)
    path = bin_dir / name
    path.write_text(f"#!{sys.executable}\nimport sys\nargs = sys.argv[1:]\n{body}\n")
    path.chmod(0o755)


def run(script, arguments, bin_dir=None):
    env = dict(os.environ)
    if bin_dir:
        env["PATH"] = f"{bin_dir}{os.pathsep}{env['PATH']}"
    result = subprocess.run(
        [sys.executable, str(SCRIPTS / script), *map(str, arguments)], capture_output=True, text=True, env=env
    )
    assert result.returncode == 0, result.stderr


def test_hmm_rows_are_reported_hits_with_their_native_columns(tmp_path):
    stand_in(tmp_path / "bin", "hmmsearch", f"open(args[args.index('--tblout') + 1], 'w').write({TBLOUT!r})")
    query, profile = tmp_path / "q.faa", tmp_path / "p.hmm"
    query.write_text(">prot_1\nMAAA\n")
    profile.write_text("HMMER3/f\n")
    tblout, status_path = tmp_path / "hits.tbl", tmp_path / "status.tsv"
    run(
        "extensions/run_hmm_profile.py",
        [
            "--query",
            query,
            "--profile",
            profile,
            "--tblout",
            tblout,
            "--status",
            status_path,
            "--label",
            "pfam",
        ],
        tmp_path / "bin",
    )
    status_row = read(status_path)[0]
    assert status_row["status"] == "completed"
    assert status_row["reporting_threshold"].startswith("hmmsearch default: sequence E-value <= 10")
    assert status_row["family_assignment"].startswith("none: no --cut_ga")
    out = tmp_path / "summary.tsv"
    summary.hmm("pfam", tblout, status_path, out)
    row = read(out)[0]
    assert (row["query"], row["query_accession"]) == ("PF00001_profile", "PF00001.22")
    assert (row["domains_reported"], row["domains_included"]) == ("2", "1")
    assert row["report_term"] == "similarity_hit (reporting_threshold); not a family assignment"
    manifest = tmp_path / "manifest.tsv"
    summary.hmm_manifest(["pfam"], [out], [status_path], manifest)
    entry = read(manifest)[0]
    assert entry["reporting_threshold"] == status_row["reporting_threshold"]
    assert entry["family_assignment"] == status_row["family_assignment"]
    assert entry["report_term"] == "similarity_hit (reporting_threshold); not a family assignment"


def hit(query, pident, qcov, scov):
    return [query, "subject", pident, 100, 0, 0, 1, 100, 1, 100, "1e-20", 100, qcov, scov, "title"]


def test_diamond_summary_names_search_filter_and_strict_rule(tmp_path):
    rows = "".join("\t".join(map(str, r)) + "\n" for r in (hit("p1", 65, 80, 80), hit("p2", 40, 90, 90)))
    stand_in(tmp_path / "bin", "diamond", f"open(args[args.index('--out') + 1], 'w').write({rows!r})")
    query = tmp_path / "q.faa"
    query.write_text(">p1\nMAAA\n>p2\nMCCC\n")
    (tmp_path / "card.dmnd").write_text("index")
    hits, status_path = tmp_path / "card.tsv", tmp_path / "card.status.tsv"
    arguments = ["--query", query, "--database", tmp_path / "card", "--output", hits, "--status", status_path]
    arguments += ["--database-id", "card", "--threads", "1", "--evalue", "1e-3", "--min-id", "40"]
    run("extensions/run_diamond_panel.py", arguments, tmp_path / "bin")
    search_filter = read(status_path)[0]["search_filter"]
    assert search_filter == (
        "best hit per protein; E-value <= 0.001; identity >= 40%; query cover >= 50%; subject cover >= 50%"
    )
    detail, table, manifest, index = (tmp_path / name for name in ("detail", "summary", "manifest", "index"))
    summary.diamond(["card"], [hits], [status_path], detail, table, manifest, index)
    row = read(table)[0]
    assert (row["hit_rows"], row["strict_hit_rows"]) == ("2", "1")
    assert row["search_filter"] == search_filter
    assert row["strict_rule"] == "identity >= 60% and qcovhsp >= 70% and scovhsp >= 70%"
    assert read(index)[0]["report_term"] == "similarity_hit (search_filter); strict_hit (strict_rule)"


def test_status_without_a_recorded_filter_says_so(tmp_path):
    status_path = tmp_path / "old.status.tsv"
    status_path.write_text("database\tstatus\nold\tcompleted\n")
    hits = tmp_path / "old.tsv"
    hits.write_text("")
    table = tmp_path / "summary"
    summary.diamond(["old"], [hits], [status_path], tmp_path / "d", table, tmp_path / "m", tmp_path / "i")
    assert read(table)[0]["search_filter"] == "not_recorded"


def test_diamond_retry_does_not_publish_stale_hits(tmp_path):
    stand_in(tmp_path / "bin", "diamond", "pass")
    query = tmp_path / "q.faa"
    query.write_text(">p\nMAAA\n")
    (tmp_path / "ref.dmnd").write_text("index")
    hit_path = tmp_path / "hits.tsv"
    hit_path.write_text("old hits\n")
    status_path = tmp_path / "status.tsv"
    command = [
        sys.executable,
        str(ROOT / "workflow/scripts/extensions/run_diamond_panel.py"),
        "--query",
        str(query),
        "--database",
        str(tmp_path / "ref"),
        "--output",
        str(hit_path),
        "--status",
        str(status_path),
        "--database-id",
        "ref",
        "--threads",
        "1",
    ]
    result = subprocess.run(
        command,
        env={**os.environ, "PATH": str(tmp_path / "bin") + os.pathsep + os.environ["PATH"]},
        capture_output=True,
        text=True,
    )
    assert result.returncode and "did not create output" in result.stderr
    assert hit_path.read_text() == "old hits\n" and not status_path.exists()


def test_refseq_summary_states_best_hit_and_filter(tmp_path):
    query = tmp_path / "empty.faa"
    query.write_text("")
    hits, status_path = tmp_path / "hits.tsv", tmp_path / "status.tsv"
    arguments = [
        "--query",
        query,
        "--database",
        tmp_path / "absent",
        "--output",
        hits,
        "--status",
        status_path,
    ]
    run("extensions/run_diamond_panel.py", [*arguments, "--database-id", "refseq_viral", "--threads", "1"])
    out = tmp_path / "refseq_summary.tsv"
    summary.refseq(hits, status_path, "/reference/refseq", out)
    metrics = {row["metric"]: row["value"] for row in read(out)}
    assert metrics["status"] == "no_query_sequences" and metrics["hit_rows"] == "NA"
    assert metrics["search_filter"].startswith("best hit per protein; E-value <= 1e-05")
    assert metrics["report_term"] == "best similarity hit per protein; no strict subset"


def test_phrog_manifest_says_metadata_only(tmp_path):
    source = tmp_path / "phrog_annot.tsv"
    source.write_text("phrog\tcolor\tannot\tcategory\n1\t#fff\tterminase\thead and packaging\n")
    table, manifest = tmp_path / "table.tsv", tmp_path / "manifest.tsv"
    run("extensions/phrog_metadata.py", ["--source", source, "--table", table, "--manifest", manifest])
    fields = dict(line.split("\t", 1) for line in manifest.read_text().splitlines()[1:])
    assert fields["report_term"].startswith("metadata_only")


def test_envhog_status_names_the_single_best_selection():
    rules = (ROOT / "modules/reference_annotation/rules.smk").read_text()
    assert "single highest-bitscore hit per protein" in rules
