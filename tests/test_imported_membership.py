"""Imported vOTU clusters and members go through the workflow's own membership rules (audit V54, goal
audit-batch5 K5).

The audit's case: clusters `v1 -> v1,m2,m2` with a member manifest that maps only `v1` to S1 passed
`init --members --clusters`, `check`, `plan` and the summary, which then wrote 3 members and 1 source
sample. A member listed twice, or a member without a manifest row, now stops with CFG021 and a NEXT line
at `init`, at `check`/`plan` for a configuration that names such tables, and in the summary itself. Two
valid mappings stay 2 members from 2 samples (the positive control).
"""

import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
PIPELINE = ROOT / "scripts/pipeline.py"
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from control import errors  # noqa: E402
from tables import source_functions  # noqa: E402

CATALOG = "catalog-to-virome-ecology"
MANIFEST_HEADER = (
    "joint_id\tsample_id\toriginal_id\toriginal_description\tlength\tsequence_sha256\tsource_fasta\n"
)
needs_snakemake = pytest.mark.skipif(shutil.which("snakemake") is None, reason="Snakemake is not installed")


def products(folder: Path, clusters: str, manifest: dict) -> Path:
    """A one-vOTU catalog, its four matrices, clusters and a member manifest (joint_id -> sample)."""
    folder.mkdir(parents=True)
    (folder / "votus.fna").write_text(">v1\nACGTACGTAC\n")
    for name in ("votu_counts_breadth_filtered.tsv", "votu_tpm.tsv", "votu_rpkm.tsv", "votu_mean_depth.tsv"):
        (folder / name).write_text("vOTU\tS1\tS2\nv1\t1\t2\n")
    (folder / "clusters.tsv").write_text(clusters)
    rows = "".join(f"{name}\t{sample}\t{name}\t{name}\t10\tx\tc.fna\n" for name, sample in manifest.items())
    (folder / "members.tsv").write_text(MANIFEST_HEADER + rows)
    return folder


def init(project: Path, folder: Path) -> subprocess.CompletedProcess:
    command = [sys.executable, str(PIPELINE), "init", "--project", str(project), "--recipe", CATALOG]
    command += ["--catalog", str(folder / "votus.fna"), "--abundance-dir", str(folder)]
    command += ["--members", str(folder / "members.tsv"), "--clusters", str(folder / "clusters.tsv")]
    return subprocess.run(command, capture_output=True, text=True)


def refused(result: subprocess.CompletedProcess, *words: str) -> None:
    assert result.returncode == 2, result.stdout + result.stderr
    lines = result.stderr.splitlines()
    error = next(i for i, line in enumerate(lines) if line.startswith("ERROR [CFG021]"))
    assert lines[error + 1].startswith("NEXT: "), lines
    for word in words:
        assert word in result.stderr, (word, result.stderr)


def summary_view(folder: Path) -> dict:
    manifest = source_functions.read_manifest(folder / "members.tsv")
    return source_functions.read_clusters(folder / "clusters.tsv", manifest)


AUDIT_CASE = ("v1\tv1,m2,m2\n", {"v1": "S1"})
DUPLICATE_ONLY = ("v1\tv1,m2,m2\n", {"v1": "S1", "m2": "S2"})
UNMAPPED_ONLY = ("v1\tv1,m2\n", {"v1": "S1"})
CONTROL = ("v1\tv1,m2\n", {"v1": "S1", "m2": "S2"})


@pytest.mark.parametrize(
    "case, words",
    [
        (AUDIT_CASE, ["listed more than once: m2", "not in members.tsv: m2"]),
        (DUPLICATE_ONLY, ["listed more than once: m2"]),
        (UNMAPPED_ONLY, ["not in members.tsv: m2"]),
    ],
)
def test_init_stops_on_a_duplicate_or_unmapped_member_and_writes_nothing(tmp_path, case, words):
    folder = products(tmp_path / "old", *case)
    project = tmp_path / "study"
    refused(init(project, folder), *words)
    assert not (project / "configs").exists()
    with pytest.raises(ValueError, match=r"^\[CFG021\]"):
        summary_view(folder)


def test_the_summary_counts_two_valid_mappings_as_two_members_from_two_samples(tmp_path):
    folder = products(tmp_path / "old", *CONTROL)
    result = init(tmp_path / "study", folder)
    assert result.returncode == 0, result.stderr
    assert summary_view(folder) == {
        "v1": {"cluster_member_count": 2, "cluster_source_sample_count": 2, "cluster_source_samples": "S1;S2"}
    }


@pytest.mark.parametrize(
    "clusters, manifest, words",
    [
        ("v1\tm2\n", {"v1": "S1", "m2": "S2"}, "not among their own members: v1"),
        ("v1\tv1\nv1\tv1\n", {"v1": "S1"}, "head more than one line: v1"),
        ("v1\tv1,m2\n", {"v1": "S1", "m2": "S2", "x9": "S3"}, None),
    ],
)
def test_the_other_membership_rules(tmp_path, clusters, manifest, words):
    folder = products(tmp_path / "old", clusters, manifest)
    if words is None:  # a manifest may hold sequences no cluster lists (a pilot keeps the whole manifest)
        assert summary_view(folder)["v1"]["cluster_member_count"] == 2
        return
    with pytest.raises(ValueError, match=words):
        summary_view(folder)


def test_a_manifest_with_two_rows_for_one_sequence_is_refused(tmp_path):
    folder = products(tmp_path / "old", *CONTROL)
    with (folder / "members.tsv").open("a") as handle:
        handle.write("m2\tS3\tm2\tm2\t10\tx\tc.fna\n")
    with pytest.raises(ValueError, match="more than one row for 1 sequences: m2"):
        summary_view(folder)
    refused(init(tmp_path / "study", folder), "more than one row")


@needs_snakemake
def test_check_and_plan_stop_on_tables_changed_after_init(tmp_path):
    folder = products(tmp_path / "old", *CONTROL)
    project = tmp_path / "study"
    assert init(project, folder).returncode == 0
    config = project / "configs" / CATALOG / "config.yaml"
    databases = yaml.safe_load((config.parent / "databases.yaml").read_text())
    (project / "db/v232").mkdir(parents=True)
    (project / "db/v232/RefSeq.232.g2g.parquet").write_text("fixture")
    (config.parent / "databases.yaml").write_text(
        yaml.safe_dump(
            {name: {"path": "db", "version": "232" if name == "vcontact3" else "x"} for name in databases}
        )
    )
    for command in ("check", "plan"):
        done = subprocess.run(
            [sys.executable, str(PIPELINE), command, "--config", str(config)], capture_output=True, text=True
        )
        assert done.returncode == 0, (command, done.stdout + done.stderr)
    (folder / "clusters.tsv").write_text(AUDIT_CASE[0])
    for command in ("check", "plan"):
        done = subprocess.run(
            [sys.executable, str(PIPELINE), command, "--config", str(config)], capture_output=True, text=True
        )
        refused(done, "listed more than once: m2")


def test_cfg021_is_documented_with_a_next_step():
    info = errors.REGISTRY["CFG021"]
    assert "never" in info.next_step and "init" in info.next_step
    assert "## CFG021" in (ROOT / "docs/usage/errors.md").read_text()


def test_the_workflows_own_catalog_meets_the_rules(tmp_path):
    # The same rules hold for what build_catalog.py writes: aniclust lists the representative first.
    sys.path.insert(0, str(ROOT / "workflow/scripts/catalogs"))
    import membership

    from test_catalog_pair_ani import SELF, TOY, finish, hsp, stub_path  # noqa: F401

    lengths = {"L": 180, "S": 100, "T": 100}
    rows = [
        SELF[0],
        *TOY,
        hsp("L", "T", 1, 1, "100", 180, 100),
        SELF[1],
        hsp("T", "T", 1, 1, "100", 100, 100),
    ]
    finish(tmp_path, "unique_columns", lengths, rows, "own")
    clusters = membership.read_clusters(tmp_path / "own_results/clusters.tsv")
    assert clusters == [("L", ["L", "T"]), ("S", ["S"])]
    membership.check(clusters, {name: {} for name in lengths}, tmp_path / "clusters.tsv", "members.tsv")


@needs_snakemake
def test_a_layout_import_with_a_duplicate_member_stops_with_imp003(tmp_path):
    from test_layout_import import VOTUS, assert_refused, init as layout_init, lagoon_run

    run = lagoon_run(tmp_path, "catalog")
    (run / "vcat/clusters.tsv").write_text(
        f"{VOTUS[0]}\t{VOTUS[0]},{VOTUS[1]}\n{VOTUS[1]}\t{VOTUS[1]}\n{VOTUS[2]}\t{VOTUS[2]}\n"
    )
    project = tmp_path / "study"
    assert_refused(layout_init(project, run, "catalog"), "IMP003", project, "listed more than once", VOTUS[1])


@needs_snakemake
def test_a_layout_member_column_the_summary_does_not_read_stops_at_check(tmp_path):
    # Follow-up of V54 (goal audit-batch5 A5): an import layout may name its manifest's id column
    # (`member_id`); the summary reads `joint_id` and `sample_id`/`sample`, so such a configuration
    # passed `check` and `plan` and then stopped in the summary job. Now `check` and `plan` stop it.
    from test_layout_import import LAYOUT, fill_databases, init as layout_init, lagoon_run, layout_file

    run = lagoon_run(tmp_path, "catalog")
    members = run / "vcat/members.tsv"
    members.write_text(members.read_text().replace("joint_id\t", "member_id\t", 1))
    layout = layout_file(tmp_path, LAYOUT.replace("id_column: joint_id", "id_column: member_id"))
    project = tmp_path / "study"
    result = layout_init(project, run, "catalog", layout=layout)
    assert result.returncode == 0, result.stderr  # the layout's own column agrees with its clusters
    fill_databases(project)
    config = project / "configs/from-lagoon/config.yaml"
    for command in ("check", "plan"):
        done = subprocess.run(
            [sys.executable, str(PIPELINE), command, "--config", str(config)], capture_output=True, text=True
        )
        refused(done, "no joint_id column")
    # The summary itself refuses the manifest with the same code.
    with pytest.raises(ValueError, match=r"^\[CFG021\].*no joint_id column"):
        source_functions.read_manifest(members)


def test_a_manifest_without_a_sample_column_is_refused(tmp_path):
    # A manifest without `sample_id` or `sample` would give every vOTU 0 source samples.
    folder = products(tmp_path / "old", *CONTROL)
    text = (folder / "members.tsv").read_text().replace("\tsample_id\t", "\torigin\t", 1)
    (folder / "members.tsv").write_text(text)
    with pytest.raises(ValueError, match=r"^\[CFG021\].*no sample_id or sample column"):
        summary_view(folder)
    refused(init(tmp_path / "study", folder), "no sample_id or sample column")
