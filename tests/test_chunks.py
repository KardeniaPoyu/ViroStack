"""Chunking kit (workflow/scripts/lib/chunks.py): split in order, merge in order, off by default."""

import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow/scripts"))
from control.config import ConfigError  # noqa: E402
from control.lock import classify  # noqa: E402
from control.native import check_native  # noqa: E402
from lib import chunks  # noqa: E402

EXAMPLE = ROOT / "examples/modules/contig_gc"
COPIED = ("workflow", "config", "scripts", "resources", "profiles", "modules")


def fasta(n):
    return "".join(f">s{i}\n{'A' * (10 * (i % 4 + 1))}\nCC\n" for i in range(n))


def test_split_keeps_order_and_every_record(tmp_path):
    source = tmp_path / "in.fa"
    source.write_text(fasta(9))
    outputs = [tmp_path / f"p{i}.fa" for i in range(4)]
    counts = chunks.split_fasta(source, outputs)
    assert sum(counts) == 9 and all(counts)
    assert "".join(path.read_text() for path in outputs) == source.read_text()


def test_more_pieces_than_records_leaves_empty_pieces(tmp_path):
    source = tmp_path / "in.fa"
    source.write_text(fasta(2))
    outputs = [tmp_path / f"p{i}.fa" for i in range(4)]
    assert chunks.split_fasta(source, outputs) == [1, 1, 0, 0]
    assert outputs[3].read_text() == ""


def test_merge_keeps_one_header_and_order_and_refuses_another_header(tmp_path):
    parts = [tmp_path / name for name in ("a.tsv", "b.tsv", "c.tsv")]
    parts[0].write_text("id\tx\n1\ta\n")
    parts[1].write_text("")
    parts[2].write_text("id\tx\n2\tb\n")
    assert chunks.merge_tables(parts, tmp_path / "m.tsv") == 2
    assert (tmp_path / "m.tsv").read_text() == "id\tx\n1\ta\n2\tb\n"
    parts[2].write_text("id\ty\n2\tb\n")
    with pytest.raises(ValueError, match="header differs"):
        chunks.merge_tables(parts, tmp_path / "m.tsv")


def test_equal_when_split_tells_a_per_record_step_from_a_whole_input_one(tmp_path):
    def per_record(source, target):
        rows = [
            f"{h[1:].strip()}\t{len(b.strip())}\n" for h, b in chunks.read_fasta(Path(source).read_text())
        ]
        Path(target).write_text("id\tlength\n" + "".join(rows))

    def whole_input(source, target):  # a statistic over all records changes when the input is split
        records = chunks.read_fasta(Path(source).read_text())
        Path(target).write_text(f"count\n{len(records)}\n")

    assert chunks.equal_when_split(per_record, fasta(7), 3, tmp_path / "a")
    assert not chunks.equal_when_split(whole_input, fasta(7), 3, tmp_path / "b")


def test_command_line_chunk_counts_are_refused():
    with pytest.raises(ConfigError) as caught:
        check_native(["--set-scatter", "contig_gc_table=4"])
    assert caught.value.code == "RUN008" and "chunks.STEP" in str(caught.value)


def test_chunk_counts_are_operational():
    assert classify("modules.contig_gc.parameters.chunks.table", set()) == "[operational]"
    assert classify("modules.contig_gc.parameters.min_length", set()) == "[method]"


def test_every_shipped_template_defaults_its_chunks_to_one():
    templates = sorted((ROOT / "config/modules").glob("*.yaml")) + sorted(ROOT.glob("modules/*/config.yaml"))
    for path in templates:
        data = yaml.safe_load(path.read_text()) or {}
        for step, count in (data.get("chunks") or {}).items():
            assert count == 1 and not isinstance(count, bool), f"{path}: chunks.{step} = {count!r}"


def checkout(tmp_path):
    copy = tmp_path / "checkout"
    shutil.copytree(ROOT / "tests/fixtures", copy / "tests/fixtures")
    for name in COPIED:
        if (ROOT / name).is_dir():
            shutil.copytree(
                ROOT / name, copy / name, ignore=shutil.ignore_patterns("__pycache__", ".snakemake")
            )
    shutil.copytree(EXAMPLE, copy / "modules/contig_gc")
    return copy


def test_the_example_conforms_and_a_raised_default_does_not(tmp_path):
    copy = checkout(tmp_path)
    run = [sys.executable, "scripts/module_conformance.py"]
    result = subprocess.run(run, cwd=copy, capture_output=True, text=True)
    assert result.returncode == 0 and "contig_gc: conforms" in result.stdout, result.stdout
    (copy / "modules/contig_gc/config.yaml").write_text("chunks:\n  table: 4\n")
    result = subprocess.run(run, cwd=copy, capture_output=True, text=True)
    assert result.returncode == 1 and "chunks.table must default to 1" in result.stdout


def plan(copy, tmp_path, parameters):
    code = (
        "import importlib.util\n"
        "spec = importlib.util.spec_from_file_location('pf', 'scripts/plan_fingerprint.py')\n"
        "pf = importlib.util.module_from_spec(spec); spec.loader.exec_module(pf)\n"
        "from pathlib import Path\n"
        f"project = Path({str(tmp_path / 'project')!r})\n"
        f"modules = {{'contig_gc': {{'enabled': True, 'parameters': {parameters!r}}}}}\n"
        "config = pf.make_project(project, modules)\n"
        "result = pf.dry_run(config, project)\n"
        "print(result.stdout + result.stderr)"
    )
    result = subprocess.run([sys.executable, "-c", code], cwd=copy, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    return result.stdout


@pytest.mark.skipif(shutil.which("snakemake") is None, reason="Snakemake controller unavailable")
def test_one_chunk_plans_the_unsplit_rule_and_more_chunks_split_per_sample(tmp_path):
    copy = checkout(tmp_path)
    whole = plan(copy, tmp_path / "one", {})
    assert "rule contig_gc:" in whole and "contig_gc_split" not in whole
    split = plan(copy, tmp_path / "three", {"chunks": {"table": 3}})
    assert "rule contig_gc_split:" in split and "rule contig_gc_merge:" in split
    assert "pieces/3-of-3.tsv" in split and "rule contig_gc:" not in split
    bad = plan(copy, tmp_path / "zero", {"chunks": {"table": 0}})
    assert "chunks.table must be a positive integer" in bad
