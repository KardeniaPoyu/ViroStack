from pathlib import Path
from types import SimpleNamespace
import gzip
import hashlib
import importlib.util
import json
import os
import sys
import pytest

ROOT = Path(__file__).resolve().parents[1]


def module(name, path):
    spec = importlib.util.spec_from_file_location(name, ROOT / path)
    obj = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(obj)
    return obj


ext = module("extension_operations", "workflow/scripts/extensions/operations.py")
host = module("host_operations", "modules/host_prediction/scripts/iphop.py")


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


def tree_fixture(tmp_path, tree="(a:1);"):
    genomes = tmp_path / "genomes"
    trees = tmp_path / "trees"
    genomes.mkdir()
    trees.mkdir()
    (genomes / "a.fa").write_text(">c\nACGT\n")
    (trees / "bacteria.decorated.tree").write_text(tree)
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


# Stands in for `iphop add_to_db`: like iPHoP, it keeps the base host rows that are leaves of the
# supplied trees, adds the new genomes, and drops every other base row without a word.
FAKE_IPHOP = r"""
import re
import sys
from pathlib import Path

args = sys.argv[1:]
assert args[0] == "add_to_db"
option = dict(zip(args[1::2], args[2::2]))
leaves = set()
for tree in Path(option["--gtdb_dir"]).glob("*.decorated.tree"):
    leaves.update(re.findall(r"[(,]\s*'?([^'():,;\s]+)", tree.read_text()))
out = Path(option["--out_dir"])
(out / "db").mkdir(parents=True)
(out / "db_infos").mkdir()
header, *rows = (Path(option["--db_dir"]) / "db_infos/Host_Genomes.tsv").read_text().splitlines()
rows = [row for row in rows if row.split("\t")[0] in leaves]
rows += [path.stem + "\tadded" for path in sorted(Path(option["--fna_dir"]).glob("*.fna"))]
(out / "db_infos/Host_Genomes.tsv").write_text("\n".join([header, *rows]) + "\n")
"""

BASE_HOSTS = (
    "Genome\tTaxonomy\n"
    "RS_GCF_000005845.2\td__Bacteria;g__Escherichia\n"
    "GB_GCA_002401495.1\td__Bacteria;g__Pseudomonas\n"
    "RS_GCF_000195955.2\td__Bacteria;g__Mycobacterium\n"
    "GEM_3300012345_12\td__Bacteria;g__UBA1\n"
    "IMG_2501234567\td__Archaea;g__Methanosarcina\n"
)
# Same GTDB release as the base: every base GTDB host is a leaf. Internal nodes carry support and
# quoted GTDB taxonomy (with ';' inside), one leaf is quoted, and all carry branch lengths.
MATCHING_TREE = (
    "(('RS_GCF_000005845.2':0.1,GB_GCA_002401495.1:0.2)'100.0:g__Escherichia; s__E coli':0.05,"
    "(RS_GCF_000195955.2:0.3,a:0.4)95:0.1)'d__Bacteria';\n"
)
# Another GTDB release: two base hosts are missing and a host the base does not have appears.
OTHER_RELEASE_TREE = "((RS_GCF_000005845.2:0.1,GB_GCA_900000001.1:0.2)'100.0:g__Escherichia':0.05,a:0.4);\n"


def custom_host_args(tmp_path, monkeypatch, tree, base_hosts=BASE_HOSTS):
    genomes, trees, manifest, base_manifest = tree_fixture(tmp_path, tree)
    database = tmp_path / "iphop_db"
    (database / "db_infos").mkdir(parents=True)
    if base_hosts is not None:
        (database / "db_infos/Host_Genomes.tsv").write_text(base_hosts)
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    fake = bin_dir / "iphop"
    fake.write_text(f"#!{sys.executable}\n{FAKE_IPHOP}")
    fake.chmod(0o755)
    monkeypatch.setenv("PATH", f"{bin_dir}{os.pathsep}{os.environ['PATH']}")
    return SimpleNamespace(
        out=str(tmp_path / "custom"),
        genomes=str(genomes),
        trees=str(trees),
        tree_manifest=str(manifest),
        database_manifest=str(base_manifest),
        database=str(database),
        threads=1,
    )


def test_newick_leaves_skip_internal_labels_lengths_and_comments(tmp_path):
    tree = tmp_path / "t.decorated.tree"
    tree.write_text("(('it''s':1[&c=1],\n  b)'0.9:p__X; c__Y':2,RS_GCF_000005845.2:3.5e-2)root;")
    assert host.tree_leaves(tree) == {"it's", "b", "RS_GCF_000005845.2"}


def test_custom_database_matching_tree_drops_only_non_gtdb_base_hosts(tmp_path, monkeypatch, capsys):
    args = custom_host_args(tmp_path, monkeypatch, MATCHING_TREE)
    host.build_custom(args)
    record = json.loads((tmp_path / "custom/custom_database.json").read_text())
    audit = record["base_hosts"]
    assert {key: audit[key] for key in audit if key.endswith(("rows", "trees"))} == {
        "base_rows": 5,
        "base_gtdb_rows": 3,
        "base_other_rows": 2,
        "gtdb_rows_absent_from_trees": 0,
    }
    assert (audit["gtdb_rows_kept"], audit["gtdb_rows_dropped"]) == (3, 0)
    # Non-GTDB base genomes never reach a custom database; they are counted on their own.
    assert (audit["other_rows_kept"], audit["other_rows_dropped"]) == (0, 2)
    assert audit["gtdb_dropped_examples"] == []
    assert audit["tree_leaves"] == 4
    assert record["genomes"][0]["membership"] == "included"
    assert "dropped 0 of 3 GTDB-accession rows (0 absent from the supplied trees)" in capsys.readouterr().err


def test_custom_database_records_gtdb_hosts_lost_to_another_release(tmp_path, monkeypatch, capsys):
    args = custom_host_args(tmp_path, monkeypatch, OTHER_RELEASE_TREE)
    host.build_custom(args)  # recorded, not fatal
    audit = json.loads((tmp_path / "custom/custom_database.json").read_text())["base_hosts"]
    assert audit["gtdb_rows_absent_from_trees"] == 2
    assert (audit["gtdb_rows_kept"], audit["gtdb_rows_dropped"]) == (1, 2)
    assert (audit["other_rows_kept"], audit["other_rows_dropped"]) == (0, 2)
    assert audit["gtdb_dropped_examples"] == ["GB_GCA_002401495.1", "RS_GCF_000195955.2"]
    err = capsys.readouterr().err
    assert "kept 1 of 5 base host rows" in err
    assert "dropped 2 of 3 GTDB-accession rows (2 absent from the supplied trees)" in err


def test_custom_database_dropped_examples_are_capped(tmp_path, monkeypatch):
    many = "".join(f"GB_GCA_{n:09d}.1\td__Bacteria\n" for n in range(30))
    args = custom_host_args(tmp_path, monkeypatch, OTHER_RELEASE_TREE, BASE_HOSTS + many)
    host.build_custom(args)
    audit = json.loads((tmp_path / "custom/custom_database.json").read_text())["base_hosts"]
    assert audit["gtdb_rows_dropped"] == 32
    assert len(audit["gtdb_dropped_examples"]) == 20


@pytest.mark.parametrize(
    "base_hosts,message",
    [(None, "Cannot audit base iPHoP hosts"), ("Name\tTaxonomy\nx\ty\n", "no Genome column")],
)
def test_custom_database_needs_a_readable_base_host_table(tmp_path, monkeypatch, base_hosts, message):
    args = custom_host_args(tmp_path, monkeypatch, MATCHING_TREE, base_hosts)
    with pytest.raises(ValueError, match=message):
        host.build_custom(args)
    assert not (tmp_path / "custom/database").exists()  # add_to_db never ran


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

    def fake_split(command, check):
        calls.append(command)
        passed = Path(command[command.index("--input_file") + 1])
        assert passed.read_bytes() == contents
        Path(command[command.index("--split_dir") + 1], "batch_00000.fna").write_bytes(contents)

    def fake_batches(batches, database, work, groups):
        for name in host.TABLES:
            table = work / "native" / batches[0] / name
            table.parent.mkdir(parents=True, exist_ok=True)
            table.write_text("header\n")

    monkeypatch.setattr(host.subprocess, "run", fake_split)
    monkeypatch.setattr(host, "run_batches", fake_batches)
    monkeypatch.setattr(
        host,
        "shared_removal_database",
        lambda batches, database, work, groups: {"database": database, "record": {}},
    )
    host.predict(
        SimpleNamespace(
            query=str(query),
            out=str(out),
            work=str(tmp_path / "work"),
            database="db",
            threads=1,
            custom_record=None,
        )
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
