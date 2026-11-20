from pathlib import Path
from types import SimpleNamespace
import gzip
import hashlib
import importlib.util
import json
import sys
import pytest

ROOT = Path(__file__).resolve().parents[1]


def module(name, path):
    spec = importlib.util.spec_from_file_location(name, ROOT / path)
    obj = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(obj)
    return obj


ext = module("extension_operations", "workflow/scripts/extensions/operations.py")
host = module("host_operations", "workflow/scripts/host/iphop.py")


def test_concat_mixed_fastq_encoding(tmp_path):
    a = tmp_path / "a.fq"
    b = tmp_path / "b.fq.gz"
    a.write_bytes(b"@r/1\nAC\n+\nII\n")
    with gzip.open(b, "wb") as handle:
        handle.write(b"@r/2\nGT\n+\nII\n")
    output = tmp_path / "pair.fq.gz"
    ext.concat_reads([a, b], output)
    with gzip.open(output, "rb") as handle:
        assert handle.read() == b"@r/1\nAC\n+\nII\n@r/2\nGT\n+\nII\n"


def test_gzip_fasta_is_staged_for_reference_tools(tmp_path, monkeypatch):
    sequence = b">v1 with comment\nACGT\n"
    compressed = tmp_path / "catalog.fa"
    compressed.write_bytes(gzip.compress(sequence))
    shared = tmp_path / "reference.fna"
    ext.stage_fasta(SimpleNamespace(input=compressed, out=shared))
    assert shared.read_bytes() == sequence

    def tool(argv):
        if argv[0] == "minced":
            assert Path(argv[5]).read_bytes() == sequence
            Path(argv[6]).touch()
            Path(argv[7]).touch()
        else:
            assert Path(argv[argv.index("-query") + 1]).read_bytes() == sequence
            assert argv[argv.index("-evalue") + 1] == "1e-5"
            Path(argv[argv.index("-out") + 1]).touch()

    monkeypatch.setattr(ext, "run", tool)
    ext.minced(SimpleNamespace(input=compressed, out=tmp_path / "arrays", min_repeats=3, sample="S1"))
    for suffix in ("nhr", "nin", "nsq"):
        (tmp_path / f"res.{suffix}").write_text("fixture index")
    matches = tmp_path / "hits.tsv"
    ext.resfinder(SimpleNamespace(input=compressed, database=tmp_path / "res", out=matches, threads=2))
    assert matches.is_file()


def test_minced_retry_uses_only_this_attempt_native_outputs(tmp_path, monkeypatch):
    assembly = tmp_path / "assembly.fa"
    assembly.write_text(">c\nACGT\n")
    out = tmp_path / "results"
    out.mkdir()
    (out / "crisprs.txt").write_text("old report")
    (out / "arrays.gff").write_text("old arrays")
    (out / "crisprs_spacers.fa").write_text(">old\nACGT\n")
    args = SimpleNamespace(input=assembly, out=out, min_repeats=3, sample="S1")
    monkeypatch.setattr(ext, "run", lambda argv: None)
    with pytest.raises(ValueError, match="did not produce"):
        ext.minced(args)
    assert not (out / "status.json").exists()

    def empty_tool(argv):
        Path(argv[6]).touch()
        Path(argv[7]).touch()

    monkeypatch.setattr(ext, "run", empty_tool)
    ext.minced(args)
    assert json.loads((out / "status.json").read_text())["state"] == "no_hits"
    assert (out / "spacers.fna").read_bytes() == b""
    assert not (out / "crisprs_spacers.fa").exists()


def test_spacer_thresholds_preserve_protocol(tmp_path):
    source = tmp_path / "raw.tsv"
    output = tmp_path / "hits.tsv"
    source.write_text(
        "a\tv\t95\t19\t1\t0\t20\t1\t19\t1\t19\t1e-9\t50\n"
        "b\tv\t94.9\t20\t0\t0\t20\t1\t20\t1\t20\t1e-9\t50\n"
        "c\tv\t99\t18\t0\t0\t20\t1\t18\t1\t18\t1e-9\t50\n"
    )
    assert ext.filter_spacer_hits(source, output) == 1
    assert output.read_text().splitlines()[1].startswith("a\t")


def test_spacer_schema_mismatch_rejected(tmp_path):
    source = tmp_path / "raw"
    source.write_text("a\tv\t99\n")
    with pytest.raises(ValueError, match="column count"):
        ext.filter_spacer_hits(source, tmp_path / "out")


def test_no_spacers_is_data_not_blast_execution(tmp_path, monkeypatch):
    empty = tmp_path / "empty.fa"
    empty.write_text("")
    monkeypatch.setattr(ext, "run", lambda *a, **k: pytest.fail("BLAST should not run with no spacers"))
    ext.spacer_match(SimpleNamespace(out=str(tmp_path / "result"), inputs=[str(empty)]))
    assert json.loads((tmp_path / "result/status.json").read_text())["status"] == "no_spacers_detected"


def tree_fixture(tmp_path):
    genomes = tmp_path / "genomes"
    trees = tmp_path / "trees"
    genomes.mkdir()
    trees.mkdir()
    (genomes / "a.fa").write_text(">c\nACGT\n")
    (trees / "bacteria.decorated.tree").write_text("(a:1);")
    base = tmp_path / "base.json"
    base.write_text('{"version":"example"}')
    manifest = tmp_path / "tree.json"
    data = {
        "schema_version": 1,
        "gtdb_release": "example-release",
        "database_manifest_sha256": host.digest(base),
        "genomes": {"a.fa": host.digest(genomes / "a.fa")},
        "trees": {"bacteria.decorated.tree": host.digest(trees / "bacteria.decorated.tree")},
    }
    manifest.write_text(json.dumps(data))
    return genomes, trees, manifest, base


def test_custom_host_manifest_checks_actual_genome_content(tmp_path):
    genomes, trees, manifest, base = tree_fixture(tmp_path)
    assert len(host.validate_tree_manifest(genomes, trees, manifest, base)[0]) == 1
    (genomes / "a.fa").write_text(">c\nTTTT\n")
    with pytest.raises(ValueError, match="genome identities"):
        host.validate_tree_manifest(genomes, trees, manifest, base)


def test_custom_host_manifest_rejects_other_base(tmp_path):
    genomes, trees, manifest, base = tree_fixture(tmp_path)
    base.write_text('{"version":"different"}')
    with pytest.raises(ValueError, match="another iPHoP base"):
        host.validate_tree_manifest(genomes, trees, manifest, base)


def test_empty_host_query_never_claims_prediction(tmp_path, monkeypatch):
    query = tmp_path / "empty.fa"
    query.write_text("")
    monkeypatch.setattr(host.subprocess, "run", lambda *a, **k: pytest.fail("No empty prediction"))
    host.predict(SimpleNamespace(query=str(query), out=str(tmp_path / "out")))
    record = json.loads((tmp_path / "out/predictions.json").read_text())
    assert record["status"] == "no_viral_sequences" and record["files"] == []


def test_metaphlan_failure_cannot_reuse_stale_profile(tmp_path, monkeypatch):
    output = tmp_path / "profile.tsv"
    output.write_text("UNCLASSIFIED\t-1\t100\n")
    monkeypatch.setattr(ext.subprocess, "run", lambda *a, **k: SimpleNamespace(returncode=1))
    args = SimpleNamespace(
        out=str(output),
        reads=["a", "b"],
        database="db",
        index="index",
        threads=1,
        sample="sample",
        status=str(tmp_path / "status.json"),
    )
    with pytest.raises(ValueError, match="Missing or empty tool output"):
        ext.metaphlan(args)
    assert not (tmp_path / "status.json").exists()


def test_empty_function_query_has_explicit_status(tmp_path):
    import subprocess

    query = tmp_path / "proteins.faa"
    query.write_text("")
    for script, extra in [
        (
            "run_diamond_panel.py",
            ["--database", str(tmp_path / "missing"), "--database-id", "example", "--threads", "1"],
        ),
        ("run_hmm_profile.py", ["--profile", str(tmp_path / "missing"), "--label", "example"]),
    ]:
        output = tmp_path / (script + ".tsv")
        status = tmp_path / (script + ".status.tsv")
        flag = "--output" if script.startswith("run_diamond") else "--tblout"
        result = subprocess.run(
            [
                sys.executable,
                str(ROOT / "workflow/scripts/extensions" / script),
                "--query",
                str(query),
                flag,
                str(output),
                "--status",
                str(status),
                *extra,
            ],
            capture_output=True,
            text=True,
        )
        assert result.returncode == 0, result.stderr
        assert output.read_text() == "" and "no_query_sequences" in status.read_text()


@pytest.mark.parametrize("extension", [".bt2", ".bt2l"])
def test_bowtie_index_accepts_complete_native_small_or_large(tmp_path, monkeypatch, extension):
    def build(argv, **kwargs):
        prefix = str(argv[-1])
        for suffix in [".1", ".2", ".3", ".4", ".rev.1", ".rev.2"]:
            Path(prefix + suffix + extension).write_bytes(b"index")

    monkeypatch.setattr(ext, "run", build)
    out = tmp_path / "index"
    ext.bowtie_index(SimpleNamespace(out=str(out), threads=1, input="catalog.fa"))
    assert len(json.loads((out / "index.json").read_text())["files"]) == 6


def test_bowtie_partial_index_is_not_completed(tmp_path, monkeypatch):
    monkeypatch.setattr(ext, "run", lambda *args, **kwargs: None)
    with pytest.raises(ValueError, match="all six"):
        ext.bowtie_index(SimpleNamespace(out=str(tmp_path / "index"), threads=1, input="catalog.fa"))


@pytest.mark.parametrize("contents", [b"\n ", b">v1\nACGT\n"])
def test_gzip_host_query_preserves_original_identity_and_stages_plain_text(tmp_path, monkeypatch, contents):
    query = tmp_path / "catalog.gz"
    query.write_bytes(gzip.compress(contents))
    out = tmp_path / "out"
    calls = []

    def fake_predict(command, check):
        calls.append(command)
        passed = Path(command[command.index("--fa_file") + 1])
        assert passed.read_bytes() == contents
        native = out / "native"
        native.mkdir()
        for level in ("genus", "genome"):
            (native / f"Host_prediction_to_{level}_m90.tsv").write_text("header\n")

    monkeypatch.setattr(host.subprocess, "run", fake_predict)
    host.predict(
        SimpleNamespace(query=str(query), out=str(out), database="db", threads=1, custom_record=None)
    )
    record = json.loads((out / "predictions.json").read_text())
    assert record["query_sha256"] == hashlib.sha256(query.read_bytes()).hexdigest()
    assert bool(calls) == contents.startswith(b">")


@pytest.mark.parametrize("payload", [b"tool failed\n", b">empty\n"])
@pytest.mark.parametrize("compressed", [False, True])
def test_spacer_match_rejects_malformed_nonempty_reference(tmp_path, monkeypatch, payload, compressed):
    catalog = tmp_path / "catalog.fna"
    catalog.write_bytes(gzip.compress(payload) if compressed else payload)
    spacers = tmp_path / "spacers.fna"
    spacers.write_text(">s1\nACGT\n")
    out = tmp_path / "match"
    monkeypatch.setattr(
        ext, "run", lambda *a, **kw: pytest.fail("Malformed references must fail before BLAST")
    )
    args = SimpleNamespace(
        out=out, inputs=[spacers], catalog=catalog, threads=1, min_identity=95, max_mismatch=1
    )
    with pytest.raises(ValueError, match="header|empty sequence"):
        ext.spacer_match(args)
    assert not (out / "status.json").exists()
