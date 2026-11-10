"""Functional panel aggregation behavior and selected-only DAG fixtures."""

import csv
import importlib.util
import shutil
import subprocess
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location(
    "functional_summary", ROOT / "workflow/scripts/functional_summary/summarize.py"
)
f = importlib.util.module_from_spec(spec)
spec.loader.exec_module(f)


def status(path, database, state="completed"):
    path.write_text(f"database\tstatus\n{database}\t{state}\n")
    return path


def hits(path, rows):
    path.write_text("".join("\t".join(map(str, row)) + "\n" for row in rows))
    return path


def hit(query, pident, qcov, scov):
    return [query, "subject", pident, 100, 0, 0, 1, 100, 1, 100, "1e-20", 100, qcov, scov, "annotation"]


def read(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def test_diamond_threshold_counts_and_unassessed_state(tmp_path):
    a = hits(tmp_path / "a.tsv", [hit("p1", 60, 70, 70), hit("p2", 59.9, 70, 70), hit("p3", 80, 69.9, 80)])
    b = hits(tmp_path / "b.tsv", [])
    detail, summary, manifest, index = (tmp_path / x for x in ("detail", "summary", "manifest", "index"))
    f.diamond(
        ["a", "b"],
        [a, b],
        [status(tmp_path / "a.status", "a"), status(tmp_path / "b.status", "b", "no_query_sequences")],
        detail,
        summary,
        manifest,
        index,
        {"a": "curated"},
    )
    assert [x["strict"] for x in read(detail)] == ["1", "0", "0"]
    rows = read(summary)
    assert rows[0]["hit_rows"] == "3" and rows[0]["strict_hit_rows"] == "1"
    assert rows[1]["status"] == "no_query_sequences" and rows[1]["hit_rows"] == "NA"
    assert read(index)[0]["evidence"] == "curated" and read(index)[1]["state"] == "not_evaluated"
    a.write_text("broken\tline\n")
    with pytest.raises(ValueError, match="Malformed DIAMOND"):
        f.diamond(["a"], [a], [tmp_path / "a.status"], detail, summary, manifest, index)


def test_hmm_reads_tblout_best_domain_fields_not_domain_counts(tmp_path):
    # 18 fixed fields followed by free-text description; fields 12/13 differ from 7/8.
    h = tmp_path / "raw.tbl"
    h.write_text("# heading\nprotein - profile - 1e-50 99 0 2e-22 48 0 1.3 1 4 5 6 7 8 9 description\n")
    out = tmp_path / "summary"
    f.hmm("profile", h, status(tmp_path / "s", "profile"), out)
    row = read(out)[0]
    assert (
        row["full_evalue"] == "1e-50"
        and row["best_domain_evalue"] == "2e-22"
        and row["best_domain_score"] == "48"
    )
    h.write_text("bad record\n")
    with pytest.raises(ValueError, match="Malformed HMMER"):
        f.hmm("profile", h, tmp_path / "s", out)


def test_amr_counts_and_refseq_first_hit_is_counted(tmp_path):
    amr = tmp_path / "amr.tsv"
    amr.write_text("Class\tGene symbol\nAMR\tg1\nAMR\tg2\n")
    out = tmp_path / "amr_summary"
    f.amr(amr, out)
    assert read(out) == [
        {"level": "class", "name": "AMR", "hit_rows": "2"},
        {"level": "gene", "name": "g1", "hit_rows": "1"},
        {"level": "gene", "name": "g2", "hit_rows": "1"},
    ]
    amr.write_text("unknown\tother\na\tb\n")
    with pytest.raises(ValueError, match="class or gene"):
        f.amr(amr, out)
    ref = hits(tmp_path / "ref.tsv", [hit("p1", 70, 80, 80), hit("p2", 80, 90, 90)])
    audit = tmp_path / "ref_summary"
    f.refseq(ref, status(tmp_path / "ref.status", "refseq_viral"), "/reference/refseq", audit)
    rows = {r["metric"]: r["value"] for r in read(audit)}
    assert rows["hit_rows"] == "2" and rows["output_columns"].startswith("qseqid,sseqid,")
    ref.write_text("")
    status(tmp_path / "ref.status", "refseq_viral", "no_query_sequences")
    f.refseq(ref, tmp_path / "ref.status", "/reference/refseq", audit)
    assert {r["metric"]: r["value"] for r in read(audit)}["hit_rows"] == "NA"


def test_status_errors_never_become_zero_hits(tmp_path):
    h = hits(tmp_path / "hits", [])
    stat = status(tmp_path / "status", "other")
    with pytest.raises(ValueError, match="unusable search status"):
        f.diamond(["selected"], [h], [stat], *(tmp_path / x for x in ("a", "b", "c", "d")))
    status(stat, "selected", "no_query_sequences")
    hits(h, [hit("p", 80, 80, 80)])
    with pytest.raises(ValueError, match="No-query"):
        f.diamond(["selected"], [h], [stat], *(tmp_path / x for x in ("a", "b", "c", "d")))


SNAKEMAKE = shutil.which("snakemake")


@pytest.mark.skipif(not SNAKEMAKE, reason="Snakemake unavailable")
@pytest.mark.parametrize("all_tools", [True, False])
def test_only_selected_functional_summaries_in_native_dag(tmp_path, all_tools):
    (tmp_path / "samples.tsv").write_text("sample\ns\n")
    (tmp_path / "proteins.faa").write_text(">p\nMAA\n")
    db = {}
    for name in ("panel", "profile", "amrfinderplus", "refseq_viral"):
        (tmp_path / name).write_text("fixture")
        db[name] = {"path": name, "version": "fixture"}
    (tmp_path / "db.yaml").write_text(yaml.safe_dump(db))
    settings = (
        {"diamond_databases": ["panel"], "diamond_evidence": {"panel": "curated"}}
        if all_tools
        else {"amrfinder": True}
    )
    if all_tools:
        settings.update(
            hmm_profiles=["profile"], amrfinder=True, hmm_evidence={"profile": "profile_homology"}
        )
    modules = {"functional_annotation": {"enabled": True, "parameters": settings}}
    if all_tools:
        modules["reference_annotation"] = {"enabled": True, "parameters": {"refseq_viral": {"enabled": True}}}
    cfg = {
        "schema_version": 1,
        "defaults_contract": 3,
        "project": {"id": "fixture", "root": str(tmp_path)},
        "assay": "virome",
        "samples": "samples.tsv",
        "run": {"directory": "runs/one"},
        "databases": "db.yaml",
        "inputs": {"proteins": "proteins.faa"},
        "modules": modules,
    }
    c = tmp_path / "config.yaml"
    c.write_text(yaml.safe_dump(cfg))
    cmd = [
        SNAKEMAKE,
        "-s",
        str(ROOT / "workflow/Snakefile"),
        "--configfile",
        str(c),
        "--directory",
        str(tmp_path),
        "--runtime-source-cache-path",
        str(tmp_path / "cache"),
        "--cores",
        "2",
        "--dry-run",
        "--rerun-triggers",
        "mtime",
    ]
    result = subprocess.run(cmd, capture_output=True, text=True, timeout=90)
    assert result.returncode == 0, result.stdout + result.stderr
    assert "rule functional_amrfinder_summary:" in result.stdout
    for name in (
        "functional_diamond_summary",
        "functional_hmm_summary",
        "functional_hmm_manifest",
        "reference_refseq_summary",
    ):
        assert (f"rule {name}:" in result.stdout) == all_tools
