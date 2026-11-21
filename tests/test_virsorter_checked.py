"""run_virsorter_checked.py with a stand-in VirSorter2: pinned rule environment, private template, read-only DB."""

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
WRAPPER = ROOT / "workflow/scripts/catalogs/run_virsorter_checked.py"
TEMPLATE = "GROUP_INFO:\n  dsDNAphage:\n    MIN_GENOME_SIZE: 10000\n# provirus\nPROBA_CUTOFF: 0.5\n"

# Writes native outputs that pass check_outputs (with --prep-for-dramv) and records what it saw.
FAKE_VIRSORTER = """import json, os, sys
from pathlib import Path
argv = sys.argv[1:]
work = Path(argv[argv.index("-w") + 1])
db = Path(argv[argv.index("--db-dir") + 1])
home = Path(os.environ["HOME"])
template = home / ".virsorter" / "template-config.yaml"
Path(os.environ["FAKE_VS2_RECORD"]).write_text(json.dumps({
    "argv": argv, "home": str(home), "template": template.read_text() if template.is_file() else None,
    "bytecode": os.environ.get("PYTHONDONTWRITEBYTECODE"),
}))
if "--use-conda-off" not in argv or os.environ.get("FAKE_VS2_WRITES_DB"):
    # What VirSorter2 does without --use-conda-off: solve vs2.yaml into <db>/conda_envs.
    (db / "conda_envs" / "601b2793").mkdir(parents=True)
work.mkdir(parents=True, exist_ok=True)
(work / "final-viral-score.tsv").write_text(
    "seqname\\tdsDNAphage\\tmax_score\\tmax_score_group\\tlength\\thallmark\\tviral\\tcellular\\n"
    "phage||full\\t0.95\\t0.95\\tdsDNAphage\\t5386\\t2\\t60.0\\t0.0\\n"
)
(work / "final-viral-combined.fa").write_text(">phage||full\\nACGTACGT\\n")
(work / "final-viral-boundary.tsv").write_text(
    "seqname_new\\tfinal_max_score\\tfinal_max_score_group\\nphage||full\\t0.95\\tdsDNAphage\\n"
)
(work / "for-dramv").mkdir()
(work / "for-dramv" / "final-viral-combined-for-dramv.fa").write_text(">phage__full-cat_1\\nACGTACGT\\n")
(work / "for-dramv" / "viral-affi-contigs-for-dramv.tab").write_text(
    ">phage__full|1|l\\nphage__full__1|1|8|+|-|-|-|-|-|-|-|-\\n"
)
"""


def stage(tmp_path, sklearn="0.22.1"):
    """Fake snakemake/virsorter packages, rule tools and a VirSorter2-shaped database."""
    lib = tmp_path / "lib"
    (lib / "snakemake").mkdir(parents=True)
    (lib / "snakemake" / "__init__.py").write_text('__version__ = "5.26.0"\n')
    (lib / "snakemake" / "dag.py").write_text(
        "class DAG:\n    def check_incomplete(self):\n        return None\n"
    )
    package = lib / "virsorter"
    package.mkdir()
    (package / "__init__.py").write_text("")
    (package / "Snakefile").write_text("rule all:\n    input: []\n")
    (package / "template-config-original.yaml").write_text(TEMPLATE)
    dist = lib / f"scikit_learn-{sklearn}.dist-info"
    dist.mkdir()
    (dist / "METADATA").write_text(f"Metadata-Version: 2.1\nName: scikit-learn\nVersion: {sklearn}\n")
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    (bin_dir / "virsorter").write_text(f"#!{sys.executable}\n" + FAKE_VIRSORTER)
    for tool in ("virsorter", "prodigal", "hmmsearch"):
        if tool != "virsorter":
            (bin_dir / tool).write_text(f"#!/bin/sh\necho {tool}\n")
        (bin_dir / tool).chmod(0o755)
    db = tmp_path / "db"
    for name in ("hmm/viral/combined.hmm", "group/dsDNAphage/model", "rbs/rbs-catetory.tsv"):
        (db / name).parent.mkdir(parents=True, exist_ok=True)
        (db / name).write_text("x\n")
    query = tmp_path / "query.fna"
    query.write_text(">phage\nACGTACGT\n")
    env = dict(
        os.environ,
        PATH=f"{bin_dir}{os.pathsep}{os.environ['PATH']}",
        PYTHONPATH=str(lib),
        FAKE_VS2_RECORD=str(tmp_path / "record.json"),
    )
    return db, query, package, env


def run(tmp_path, db, query, env):
    workdir = tmp_path / "run" / "native"
    argv = [sys.executable, WRAPPER, "--workdir", workdir, "--input", query, "--db-dir", db]
    argv += ["--jobs", "2", "--prep-for-dramv"]
    done = subprocess.run([str(a) for a in argv], env=env, capture_output=True, text=True)
    return done, workdir.parent / "native.checked-state"


def listing(root):
    return sorted((str(p.relative_to(root)), p.stat().st_size, p.stat().st_mtime_ns) for p in root.rglob("*"))


def test_virsorter2_uses_the_pinned_environment_and_a_private_template(tmp_path):
    db, query, package, env = stage(tmp_path)
    before, package_before = listing(db), listing(package)
    done, state = run(tmp_path, db, query, env)
    assert done.returncode == 0, done.stderr
    record = json.loads((tmp_path / "record.json").read_text())
    # Rules run in this environment: VirSorter2 never solves vs2.yaml into the database folder.
    assert "--use-conda-off" in record["argv"]
    assert listing(db) == before
    # The template VirSorter2 reads is the packaged original plus DBDIR, in a HOME of this attempt.
    assert record["home"] == str(state / "home")
    assert record["template"] == TEMPLATE + f"DBDIR: {db.resolve()}\n"
    assert yaml.safe_load(record["template"])["DBDIR"] == str(db.resolve())
    assert record["bytecode"] == "1"
    assert listing(package) == package_before and not (package / "template-config.yaml").exists()
    identity = json.loads((state / "identity.json").read_text())
    assert identity["rule_environment"] == "wrapper_environment"
    assert identity["rule_tools"]["scikit-learn"] == "0.22.1"
    assert set(identity["rule_tools"]) == {"prodigal", "hmmsearch", "scikit-learn"}
    assert json.loads((state / "success.json").read_text())["identity"] == identity


def test_a_run_that_writes_into_the_database_fails(tmp_path):
    db, query, _, env = stage(tmp_path)
    done, state = run(tmp_path, db, query, dict(env, FAKE_VS2_WRITES_DB="1"))
    assert done.returncode != 0
    assert "changed its database folder" in done.stderr and "conda_envs" in done.stderr
    assert not (state / "success.json").exists()


@pytest.mark.parametrize("missing", ["hmmsearch", "sklearn"])
def test_rule_tools_must_come_from_this_environment(tmp_path, missing):
    db, query, _, env = stage(tmp_path, sklearn="0.23.2" if missing == "sklearn" else "0.22.1")
    if missing == "hmmsearch":
        (tmp_path / "bin" / "hmmsearch").unlink()
        # The real hmmsearch of this machine must not stand in for the environment's.
        env["PATH"] = f"{tmp_path / 'bin'}{os.pathsep}{Path(sys.executable).parent}{os.pathsep}/usr/bin:/bin"
    done, _ = run(tmp_path, db, query, env)
    assert done.returncode != 0
    assert ("hmmsearch is not on PATH" if missing == "hmmsearch" else "0.22.1 pickles") in done.stderr
    assert not (tmp_path / "record.json").exists()


# virsorter/envs/vs2.yaml of VirSorter2 2.2.4: what its rules need when it builds its own environment.
VS2_RULE_REQUIREMENTS = [
    "click",
    "last",
    "ncbi-genome-download",
    "ruamel.yaml",
    "prodigal=2.6",
    "python=3.8",
    "screed=1",
    "hmmer!=3.3.1",
    "scikit-learn=0.22.1",
    "imbalanced-learn",
    "pandas=1.2",
    "seaborn",
    "numpy<1.24",
]


def test_pinned_environment_holds_what_virsorter2_rules_need():
    sys.path.insert(0, str(ROOT / "workflow/scripts"))
    from control import envlock

    versions = envlock.pinned_versions((ROOT / "workflow/envs/virsorter2.linux-64.pin.txt").read_text())
    problems = [envlock.requirement_problem(item, versions) for item in VS2_RULE_REQUIREMENTS]
    assert [p for p in problems if p] == []
    assert versions["virsorter"] == "2.2.4" and versions["snakemake-minimal"] == "5.26.0"
