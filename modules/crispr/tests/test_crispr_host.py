"""CrisprOpenDB module: native-output parsing, failure handling, workspace preparation and DAG selection."""

import json
import shutil
import sqlite3
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[3]
SCRIPT = ROOT / "workflow/scripts/host/crispropendb.py"
sys.path.insert(0, str(ROOT / "workflow/scripts"))
sys.path.insert(0, str(ROOT / "workflow/scripts/host"))
import crispropendb as module  # noqa: E402

FAKE_CLI = """import sys
args = sys.argv[1:]
open('argv.txt', 'w').write(' '.join(args))
assert open('CrisprOpenDB/SpacersDB/CrisprOpenDB.sqlite', 'rb').read(6) == b'SQLite'
print(('v1', 'Escherichia', 2))
"""


# Laid out like the upstream CrisprOpenDB.sqlite of 2020-05-29: tables ORGANISM, SPACER_TABLE and APP,
# views SPACER_ARRAY_LENGTH (statement as in the release) and ORGANISM_SPACER.
ORGANISM = (
    "CREATE TABLE ORGANISM (GENEBANK_ID TEXT, ORGANISM_NAME TEXT, SPECIES TEXT, GENUS TEXT, FAMILY TEXT, "
    "TORDER TEXT, CLASS TEXT, PHYLUM TEXT)"
)
SPACER_TABLE = (
    "CREATE TABLE SPACER_TABLE (SPACER_ID INTEGER, GENEBANK_ID TEXT, NUMERO_LOCUS INTEGER, SPACER TEXT, "
    "SPACER_LENGTH INTEGER, POSITION_INSIDE_LOCUS INTEGER)"
)
RELEASE_SCHEMA = (
    ORGANISM,
    SPACER_TABLE,
    "CREATE TABLE APP (VERSION TEXT)",
    "CREATE VIEW SPACER_ARRAY_LENGTH as select GENEBANK_ID, NUMERO_LOCUS, count(SPACER) as COUNT_SPACER "
    "from SPACER_TABLE group by GENEBANK_ID, NUMERO_LOCUS",
    "CREATE VIEW ORGANISM_SPACER as select ORG.ORGANISM_NAME, ST.SPACER from ORGANISM ORG, SPACER_TABLE ST "
    "where ORG.GENEBANK_ID = ST.GENEBANK_ID",
)
# The query of upstream CrisprOpenDB_HostID.py (_findHost), for one spacer.
UPSTREAM_QUERY = (
    "select ST.SPACER_ID, ST.GENEBANK_ID, ORG.ORGANISM_NAME, ORG.SPECIES, ORG.GENUS, ORG.FAMILY, "
    "ORG.TORDER, ST.SPACER, ST.SPACER_LENGTH, SAL.COUNT_SPACER, ST.POSITION_INSIDE_LOCUS "
    "from ORGANISM ORG, SPACER_TABLE ST, SPACER_ARRAY_LENGTH SAL "
    "where ST.GENEBANK_ID=ORG.GENEBANK_ID and ST.GENEBANK_ID=SAL.GENEBANK_ID "
    "and ST.NUMERO_LOCUS=SAL.NUMERO_LOCUS and ST.SPACER_ID in (?)"
)


def make_sqlite(path, statements=RELEASE_SCHEMA):
    with sqlite3.connect(path) as connection:
        for statement in statements:
            connection.execute(statement)
    return path


def make_checkout(root, complete=True):
    (root / "CrisprOpenDB/SpacersDB").mkdir(parents=True)
    (root / "CL_Interface.py").write_text(FAKE_CLI)
    (root / "CrisprOpenDB/CrisprOpenDB_HostID.py").write_text("# fixture\n")
    if complete:
        (root / "CrisprOpenDB/SpacersDB/CrisprOpenDB.py").write_text("# fixture\n")
    return root / "CL_Interface.py"


def execute(*args):
    command = [sys.executable, str(SCRIPT), *map(str, args)]
    return subprocess.run(command, capture_output=True, text=True)


def parse_args(tmp_path):
    return [
        "parse",
        "--catalog",
        tmp_path / "catalog.fna",
        "--stdout",
        tmp_path / "out.txt",
        "--stderr",
        tmp_path / "err.txt",
        "--provenance",
        tmp_path / "inputs.json",
        "--evidence",
        tmp_path / "ev.tsv",
        "--status",
        tmp_path / "status.json",
    ]


def parse(tmp_path, stdout, stderr="", fasta=">v1\nACGT\n>v2\nACGT\n>v3\nACGT\n", invoked=True):
    catalog = tmp_path / "catalog.fna"
    catalog.write_text(fasta)
    (tmp_path / "out.txt").write_text(stdout)
    (tmp_path / "err.txt").write_text(stderr)
    record = {"query_sha256": module.file_hash(catalog), "invoked": invoked, "exit_code": 0}
    (tmp_path / "inputs.json").write_text(json.dumps(record))
    return execute(*parse_args(tmp_path))


def rows(tmp_path):
    lines = (tmp_path / "ev.tsv").read_text().splitlines()
    return [dict(zip(lines[0].split("\t"), line.split("\t"))) for line in lines[1:]]


def state(tmp_path):
    return json.loads((tmp_path / "status.json").read_text())["state"]


def test_predictions_levels_and_every_query_has_a_row(tmp_path):
    result = parse(tmp_path, "('v1', 'Escherichia', 2)\n('v2', 'Bacteroidales', 4)\n")
    assert result.returncode == 0, result.stderr
    table = {row["virus_id"]: row for row in rows(tmp_path)}
    assert (table["v1"]["status"], table["v1"]["host_rank"]) == ("predicted", "genus")
    assert table["v2"]["host_rank"] == "family_or_order_unresolved"
    assert table["v3"]["status"] == "no_alignment_hit_reported"
    assert table["v3"]["host"] == "" and "mag_id" not in table["v1"]
    assert state(tmp_path) == "completed"


def test_unresolved_and_explicit_no_match_tuples(tmp_path):
    out = "('v1', 'UNKNOWN', 3)\n('v2', 'No hits found. Sorry', None)\n"
    assert parse(tmp_path, out).returncode == 0
    table = {row["virus_id"]: row for row in rows(tmp_path)}
    assert table["v1"]["status"] == "unresolved_host" and table["v1"]["host_rank"] == ""
    assert table["v2"]["status"] == "no_spacer_match_at_threshold"
    assert state(tmp_path) == "no_hits"


def test_clean_no_hits_is_a_valid_zero(tmp_path):
    assert parse(tmp_path, "No hits found. Sorry!\n").returncode == 0
    assert {row["status"] for row in rows(tmp_path)} == {"no_alignment_hit_reported"}
    assert state(tmp_path) == "no_hits"


@pytest.mark.parametrize(
    "stdout,stderr",
    [
        ("", ""),
        ("No hits found. Sorry!\n", "Traceback (most recent call last):\n"),
        ("No hits found. Sorry!\n", "some warning\n"),
        ("('v1', 'E', 2)\n", "Killed\n"),
    ],
)
def test_failed_or_empty_runs_are_never_zero_predictions(tmp_path, stdout, stderr):
    result = parse(tmp_path, stdout, stderr)
    assert result.returncode != 0
    assert not (tmp_path / "ev.tsv").exists() and not (tmp_path / "status.json").exists()


@pytest.mark.parametrize(
    "stdout",
    [
        "('nope', 'E', 2)\n",
        "('v1', 'E', 2)\n('v1', 'F', 2)\n",
        "('v1', 'E', 9)\n",
        "('v1', 'E', True)\n",
        "('v1', 'E', None)\n",
        "('v1', '', 2)\n",
        "not a tuple\n",
        "['v1', 'E', 2]\n",
        "('v1', 'E')\n",
    ],
)
def test_invalid_native_lines_are_rejected(tmp_path, stdout):
    assert parse(tmp_path, stdout).returncode != 0


def test_empty_catalog_is_empty_candidates_without_tool(tmp_path):
    result = parse(tmp_path, "", fasta="", invoked=False)
    assert result.returncode == 0, result.stderr
    assert rows(tmp_path) == []
    assert state(tmp_path) == "empty_candidates"


def test_provenance_must_match_catalog_and_invocation(tmp_path):
    assert parse(tmp_path, "('v1', 'E', 2)\n", invoked=False).returncode != 0
    (tmp_path / "catalog.fna").write_text(">v1\nAAAA\n")
    assert execute(*parse_args(tmp_path)).returncode != 0


def run_args(tmp_path, catalog, cli, sqlite_path, work=None):
    return [
        "run",
        "--catalog",
        catalog,
        "--cli",
        cli,
        "--sqlite",
        sqlite_path,
        "--blast-db",
        tmp_path / "db/SpacersDB",
        "--work",
        work or tmp_path / "work",
        "--mismatches",
        2,
        "--threads",
        2,
        "--stdout",
        tmp_path / "o/stdout.txt",
        "--stderr",
        tmp_path / "o/stderr.txt",
        "--provenance",
        tmp_path / "o/inputs.json",
    ]


@pytest.fixture
def setup(tmp_path):
    (tmp_path / "db").mkdir()
    sqlite_path = make_sqlite(tmp_path / "db/CrisprOpenDB.sqlite")
    cli = make_checkout(tmp_path / "src")
    catalog = tmp_path / "catalog.fna"
    catalog.write_text(">v1\nACGT\n")
    return catalog, cli, sqlite_path


def test_run_executes_native_cli_in_isolated_workspace(tmp_path, setup):
    result = execute(*run_args(tmp_path, *setup))
    assert result.returncode == 0, result.stderr
    assert (tmp_path / "o/stdout.txt").read_text().strip() == "('v1', 'Escherichia', 2)"
    argv = (tmp_path / "work/argv.txt").read_text()
    assert "-m 2" in argv and "-a blast" in argv and "-n 2" in argv
    assert not (tmp_path / "src/argv.txt").exists()
    record = json.loads((tmp_path / "o/inputs.json").read_text())
    assert record["invoked"] and len(record["source_files"]) == 3
    assert record["sqlite"]["sha256"] and record["query_sha256"]
    assert (tmp_path / "work/CrisprOpenDB/SpacersDB/CrisprOpenDB.sqlite").is_symlink()


def test_run_empty_catalog_does_not_invoke_tool(tmp_path, setup):
    catalog, cli, sqlite_path = setup
    catalog.write_text("")
    cli.unlink()
    result = execute(*run_args(tmp_path, catalog, cli, sqlite_path))
    assert result.returncode == 0, result.stderr
    assert json.loads((tmp_path / "o/inputs.json").read_text())["invoked"] is False
    assert not (tmp_path / "work").exists()


def test_run_nonzero_exit_fails(tmp_path, setup):
    catalog, cli, sqlite_path = setup
    cli.write_text("import sys\nsys.stderr.write('boom')\nsys.exit(3)\n")
    result = execute(*run_args(tmp_path, catalog, cli, sqlite_path))
    assert result.returncode != 0 and "status 3" in result.stderr


def test_prepare_rejections(tmp_path, setup):
    catalog, cli, sqlite_path = setup
    catalog.write_text(">bad;id\nACGT\n")
    assert "Unsafe query ID" in execute(*run_args(tmp_path, catalog, cli, sqlite_path)).stderr
    catalog.write_text(">v1\nAC\n>v1\nAC\n")
    assert execute(*run_args(tmp_path, catalog, cli, sqlite_path)).returncode != 0
    catalog.write_text(">v1\nAC\n")
    (tmp_path / "src/CrisprOpenDB/SpacersDB/CrisprOpenDB.py").unlink()
    assert "incomplete" in execute(*run_args(tmp_path, catalog, cli, sqlite_path)).stderr


def test_sqlite_schema_overlap_and_foreign_link_rejected(tmp_path, setup):
    catalog, cli, sqlite_path = setup
    other = make_sqlite(tmp_path / "other.sqlite", statements=(ORGANISM,))
    assert "missing required tables" in execute(*run_args(tmp_path, catalog, cli, other)).stderr
    inside_db = run_args(tmp_path, catalog, cli, sqlite_path, work=tmp_path / "db/w")
    assert "overlap" in execute(*inside_db).stderr
    inside_src = run_args(tmp_path, catalog, cli, sqlite_path, work=tmp_path / "src/w")
    assert "overlap" in execute(*inside_src).stderr
    (tmp_path / "good").mkdir()
    good = make_sqlite(tmp_path / "good/good.sqlite")
    assert execute(*run_args(tmp_path, catalog, cli, good)).returncode == 0
    assert "another database" in execute(*run_args(tmp_path, catalog, cli, sqlite_path)).stderr


def test_sqlite_with_the_release_views_is_accepted(tmp_path):
    path = make_sqlite(tmp_path / "CrisprOpenDB.sqlite")
    with sqlite3.connect(path) as connection:
        connection.execute("INSERT INTO ORGANISM VALUES ('G1', 'E. coli', 's', 'g', 'f', 'o', 'c', 'p')")
        connection.execute("INSERT INTO SPACER_TABLE VALUES (7, 'G1', 1, 'ACGT', 4, 1)")
        connection.execute("INSERT INTO SPACER_TABLE VALUES (8, 'G1', 1, 'TTTT', 4, 2)")
        kind = "SELECT type FROM sqlite_master WHERE name = 'SPACER_ARRAY_LENGTH'"
        assert connection.execute(kind).fetchone() == ("view",)
        # The fixture answers the upstream query; COUNT_SPACER comes from the view.
        assert connection.execute(UPSTREAM_QUERY, (7,)).fetchall() == [
            (7, "G1", "E. coli", "s", "g", "f", "o", "ACGT", 4, 2, 1)
        ]
    module.check_sqlite(path)


@pytest.mark.parametrize(
    ("statements", "message"),
    [
        ((ORGANISM, SPACER_TABLE), "missing required tables or views: SPACER_ARRAY_LENGTH"),
        (
            (
                ORGANISM,
                SPACER_TABLE.replace(", POSITION_INSIDE_LOCUS INTEGER", ""),
                RELEASE_SCHEMA[3],
            ),
            "SPACER_TABLE lacks columns the upstream host query reads: POSITION_INSIDE_LOCUS",
        ),
        (
            (ORGANISM, SPACER_TABLE, RELEASE_SCHEMA[3].replace(" as COUNT_SPACER", "")),
            "SPACER_ARRAY_LENGTH lacks columns the upstream host query reads: COUNT_SPACER",
        ),
    ],
)
def test_sqlite_without_what_the_upstream_query_reads_is_refused(tmp_path, statements, message):
    path = make_sqlite(tmp_path / "CrisprOpenDB.sqlite", statements=statements)
    with pytest.raises(ValueError, match=message):
        module.check_sqlite(path)


def run_dag(tmp_path, modules, databases=True):
    (tmp_path / "samples.tsv").write_text("sample\tcontigs\nS1\tassembly.fna\n")
    for name in ["assembly.fna", "catalog.fna"]:
        (tmp_path / name).write_text(">v1\nACGTACGT\n")
    (tmp_path / "cli").mkdir()
    (tmp_path / "cli/CL_Interface.py").write_text("# structural fixture only\n")
    (tmp_path / "db").mkdir()
    names = ["crispropendb"] if databases else []
    entries = {n: {"path": "db", "version": "fixture-not-a-real-db"} for n in names}
    (tmp_path / "databases.yaml").write_text(yaml.safe_dump(entries))
    config = {
        "schema_version": 1,
        "project": {"id": "fixture", "root": str(tmp_path)},
        "assay": "metagenome",
        "samples": "samples.tsv",
        "run": {"directory": "runs/a"},
        "databases": "databases.yaml",
        "inputs": {"viral_catalog": "catalog.fna"},
        "modules": modules,
    }
    path = tmp_path / "config.yaml"
    path.write_text(yaml.safe_dump(config))
    command = shutil.which("snakemake")
    if not command:
        pytest.skip("Snakemake is not installed")
    return subprocess.run(
        [
            command,
            "-s",
            str(ROOT / "workflow/Snakefile"),
            "--configfile",
            str(path),
            "--directory",
            str(tmp_path / "runs/a"),
            "--runtime-source-cache-path",
            str(tmp_path / "cache"),
            "--cores",
            "1",
            "--rerun-triggers",
            "mtime",
            "--dry-run",
        ],
        capture_output=True,
        text=True,
    )


ENABLED = {"crispr_host_prediction": {"enabled": True, "parameters": {"cli": "cli/CL_Interface.py"}}}


def test_enabled_dag_has_both_rules_and_expected_products(tmp_path):
    result = run_dag(tmp_path, ENABLED)
    assert result.returncode == 0, result.stdout + result.stderr
    for expected in ["rule crispr_host_run", "rule crispr_host_evidence", "host_evidence.tsv", "status.json"]:
        assert expected in result.stdout


def test_disabled_module_has_no_crispr_rules(tmp_path):
    result = run_dag(tmp_path, {"viral_quality": {"enabled": True}})
    assert "crispr_host" not in result.stdout


def test_missing_cli_and_database_are_named_errors(tmp_path):
    result = run_dag(tmp_path, {"crispr_host_prediction": {"enabled": True}})
    assert result.returncode != 0 and "crispr_host_prediction.cli" in result.stdout + result.stderr
    other = tmp_path / "other"
    other.mkdir()
    result = run_dag(other, ENABLED, databases=False)
    assert result.returncode != 0 and "databases.crispropendb.path" in result.stdout + result.stderr


def test_cli_checkout_is_bound_into_source_identity_without_git_metadata(tmp_path):
    from types import SimpleNamespace

    sys.path.insert(0, str(ROOT / "workflow/scripts"))
    from control.snapshot import source_assets

    checkout = tmp_path / "CrisprOpenDB"
    (checkout / ".git").mkdir(parents=True)
    (checkout / ".git" / "HEAD").write_text("ref: refs/heads/master\n")
    (checkout / ".git" / "link").symlink_to(checkout / ".git" / "HEAD")
    (checkout / "CL_Interface.py").write_text("print('cli')\n")
    enabled = {"crispr_host_prediction"}
    ctx = SimpleNamespace(
        enabled=lambda name: name in enabled,
        module=lambda name: {"cli": str(checkout / "CL_Interface.py"), "mismatches": 2},
        project=tmp_path / "project",
        run=tmp_path / "project/run",
        repo=ROOT,
    )
    assets = source_assets(ctx)
    assert list(assets) == [str(checkout.resolve())]
    assert set(assets[str(checkout.resolve())]) == {"CL_Interface.py"}


# A checkout whose host lookup goes through its package, like CrisprOpenDB: CL_Interface.py imports
# CrisprOpenDB_HostID, which opens the SQLite through SpacersDB/CrisprOpenDB.py. Upstream opens the
# database relative to the working directory; the cluster checkout carries a local patch that opens it
# next to CrisprOpenDB_HostID.py instead (os.path.dirname(os.path.abspath(__file__))).
PACKAGE_CLI = """from CrisprOpenDB import CrisprOpenDB_HostID
print(CrisprOpenDB_HostID.find_host('v1'))
"""
HOST_ID = {
    "cwd": """from CrisprOpenDB.SpacersDB import CrisprOpenDB
def find_host(virus):
    return CrisprOpenDB.lookup('CrisprOpenDB/SpacersDB/CrisprOpenDB.sqlite', virus)
""",
    "file": """import os
from CrisprOpenDB.SpacersDB import CrisprOpenDB
def find_host(virus):
    db_dir = os.path.dirname(os.path.abspath(__file__))
    return CrisprOpenDB.lookup(os.path.join(db_dir, 'SpacersDB', 'CrisprOpenDB.sqlite'), virus)
""",
}
SPACERS_DB = """import sqlite3
def lookup(path, virus):
    with sqlite3.connect(path) as connection:
        genus = connection.execute('select GENUS from ORGANISM').fetchone()[0]
    return (virus, genus, 2)
"""


def make_package_checkout(root, resolution):
    (root / "CrisprOpenDB/SpacersDB").mkdir(parents=True)
    (root / "CL_Interface.py").write_text(PACKAGE_CLI)
    (root / "CrisprOpenDB/CrisprOpenDB_HostID.py").write_text(HOST_ID[resolution])
    (root / "CrisprOpenDB/SpacersDB/CrisprOpenDB.py").write_text(SPACERS_DB)
    (root / "README.md").write_text("fixture checkout\n")
    return root / "CL_Interface.py"


def checkout_files(root):
    return sorted(
        str(path.relative_to(root))
        for path in root.rglob("*")
        if path.is_file() and "__pycache__" not in path.parts and path.suffix != ".pyc"
    )


@pytest.fixture
def package_setup(tmp_path):
    (tmp_path / "db").mkdir()
    sqlite_path = make_sqlite(tmp_path / "db/CrisprOpenDB.sqlite")
    with sqlite3.connect(sqlite_path) as connection:
        connection.execute(
            "INSERT INTO ORGANISM VALUES ('G1', 'E. coli', 's', 'Escherichia', 'f', 'o', 'c', 'p')"
        )
    catalog = tmp_path / "catalog.fna"
    catalog.write_text(">v1\nACGT\n")
    return catalog, sqlite_path


@pytest.mark.parametrize("resolution", ["cwd", "file"])
def test_checkout_finds_the_workspace_database_however_it_resolves_the_path(
    tmp_path, package_setup, resolution
):
    catalog, sqlite_path = package_setup
    cli = make_package_checkout(tmp_path / "src", resolution)
    before = checkout_files(tmp_path / "src")
    result = execute(*run_args(tmp_path, catalog, cli, sqlite_path))
    assert result.returncode == 0, result.stderr + (tmp_path / "o/stderr.txt").read_text()
    assert (tmp_path / "o/stdout.txt").read_text().strip() == "('v1', 'Escherichia', 2)"
    # Nothing is created in the checkout (before the fix the patched lookup made an empty SQLite there).
    assert checkout_files(tmp_path / "src") == before
    assert not (tmp_path / "src/CrisprOpenDB/SpacersDB/CrisprOpenDB.sqlite").exists()
    record = json.loads((tmp_path / "o/inputs.json").read_text())
    # Provenance names the user's checkout files and their hashes, not the workspace copies.
    assert [item["path"] for item in record["source_files"]] == [
        str((tmp_path / "src" / name).resolve())
        for name in (
            "CL_Interface.py",
            "CrisprOpenDB/CrisprOpenDB_HostID.py",
            "CrisprOpenDB/SpacersDB/CrisprOpenDB.py",
        )
    ]
    assert record["source_files"][1]["sha256"] == module.file_hash(
        tmp_path / "src/CrisprOpenDB/CrisprOpenDB_HostID.py"
    )
    assert record["workspace_copy"]["root"] == str((tmp_path / "work").resolve())
    assert "CrisprOpenDB/CrisprOpenDB_HostID.py" in record["workspace_copy"]["files"]


@pytest.mark.parametrize("change", ["create", "modify", "delete"])
def test_a_run_that_changes_the_checkout_fails_and_names_the_files(tmp_path, package_setup, change):
    catalog, sqlite_path = package_setup
    src = tmp_path / "src"
    cli = make_package_checkout(src, "cwd")
    readme = (src / "README.md").resolve()
    action = {
        "create": f"open({str(src.resolve() / 'CrisprOpenDB/SpacersDB/stray.sqlite')!r}, 'w').close()",
        "modify": f"open({str(readme)!r}, 'a').write('edited')",
        "delete": f"import os; os.remove({str(readme)!r})",
    }[change]
    cli.write_text(PACKAGE_CLI + action + "\n")
    result = execute(*run_args(tmp_path, catalog, cli, sqlite_path))
    assert result.returncode != 0
    assert "changed its source checkout" in result.stderr
    name = "CrisprOpenDB/SpacersDB/stray.sqlite" if change == "create" else "README.md"
    assert name in result.stderr
    assert not (tmp_path / "o/inputs.json").exists()


def test_rerun_refreshes_stale_workspace_copies(tmp_path, package_setup):
    catalog, sqlite_path = package_setup
    src = tmp_path / "src"
    cli = make_package_checkout(src, "file")
    (src / "CrisprOpenDB/extra.py").write_text("# removed before the rerun\n")
    assert execute(*run_args(tmp_path, catalog, cli, sqlite_path)).returncode == 0
    assert (tmp_path / "work/CrisprOpenDB/extra.py").is_file()
    # An identical copy is kept; a changed source file replaces its copy; a removed one loses its copy.
    (src / "CrisprOpenDB/extra.py").unlink()
    (src / "CrisprOpenDB/SpacersDB/CrisprOpenDB.py").write_text(
        SPACERS_DB.replace("virus, genus, 2", "virus, genus, 3")
    )
    result = execute(*run_args(tmp_path, catalog, cli, sqlite_path))
    assert result.returncode == 0, result.stderr
    assert (tmp_path / "o/stdout.txt").read_text().strip() == "('v1', 'Escherichia', 3)"
    assert not (tmp_path / "work/CrisprOpenDB/extra.py").exists()
    for name in (
        "CL_Interface.py",
        "CrisprOpenDB/CrisprOpenDB_HostID.py",
        "CrisprOpenDB/SpacersDB/CrisprOpenDB.py",
    ):
        assert (tmp_path / "work" / name).read_bytes() == (src / name).read_bytes()


def test_a_run_leaves_no_bytecode_in_the_workspace(tmp_path, package_setup):
    catalog, sqlite_path = package_setup
    src = tmp_path / "src"
    cli = make_package_checkout(src, "file")
    stale = tmp_path / "work/CrisprOpenDB/__pycache__"
    stale.mkdir(parents=True)
    (stale / "old.pyc").write_bytes(b"stale")
    assert execute(*run_args(tmp_path, catalog, cli, sqlite_path)).returncode == 0
    assert not list((tmp_path / "work").rglob("__pycache__"))


def test_workspace_copy_refuses_a_link_in_place_of_a_source_file(tmp_path, package_setup):
    catalog, sqlite_path = package_setup
    src = tmp_path / "src"
    cli = make_package_checkout(src, "cwd")
    (tmp_path / "work").mkdir()
    (tmp_path / "work/CL_Interface.py").symlink_to(cli)
    result = execute(*run_args(tmp_path, catalog, cli, sqlite_path))
    assert result.returncode != 0 and "Refuse to replace" in result.stderr
    assert cli.read_text() == PACKAGE_CLI
