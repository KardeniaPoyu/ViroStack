"""Optional gathering cutoff for the HMM profile search (goal audit-batch4 O1, decision B4-D14, audit V25).

``functional_annotation.hmm_gathering_cutoff`` (default off) makes the search run ``hmmsearch --cut_ga``:
the profile database's own gathering cutoff replaces the E-value thresholds, so a reported row is a
similarity hit that meets the database's own family threshold. hmmsearch refuses ``--cut_ga`` when a
profile has no GA line, so the profile file is checked first and the run stops with CFG019.

hmmsearch is not run: a stand-in executable records its arguments and writes a tblout row.
"""

import csv
import importlib.util
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "workflow/scripts"
sys.path.insert(0, str(SCRIPTS))
from control import errors  # noqa: E402
from control.config import ConfigError, load_context  # noqa: E402

spec = importlib.util.spec_from_file_location(
    "functional_summary_o1", SCRIPTS / "functional_summary/summarize.py"
)
summary = importlib.util.module_from_spec(spec)
spec.loader.exec_module(summary)
spec = importlib.util.spec_from_file_location("test_extensions_dag_o1", ROOT / "tests/test_extensions_dag.py")
fixtures = importlib.util.module_from_spec(spec)
spec.loader.exec_module(fixtures)

TBLOUT = "prot_1 - PF00001_profile PF00001.22 1e-30 105.2 0.1 2e-20 70.0 0.0 1.2 3 0 0 3 3 2 1 description\n"


def profile_file(path, with_ga):
    """A HMMER3 profile file with one profile per entry of ``with_ga`` (True: it has a GA line)."""
    text = ""
    for number, has in enumerate(with_ga):
        text += f"HMMER3/f [3.4 | Aug 2023]\nNAME  PF0000{number}\nACC   PF0000{number}.1\nLENG  10\n"
        text += "GA    25.00 25.00;\nTC    26.00 26.00;\n" if has else "TC    26.00 26.00;\n"
        text += "HMM          A      C\n//\n"
    path.write_text(text)
    return path


def stand_in_hmmsearch(directory):
    directory.mkdir()
    path = directory / "hmmsearch"
    path.write_text(
        f"#!{sys.executable}\nimport json, sys\n"
        f"args = sys.argv[1:]\n"
        f"open({str(directory / 'argv.json')!r}, 'w').write(json.dumps(args))\n"
        f"open(args[args.index('--tblout') + 1], 'w').write({TBLOUT!r})\n"
    )
    path.chmod(0o755)
    return directory


def search(tmp_path, with_ga, *flags):
    bin_dir = stand_in_hmmsearch(tmp_path / "bin")
    query = tmp_path / "q.faa"
    query.write_text(">prot_1\nMAAA\n")
    profile = profile_file(tmp_path / "p.hmm", with_ga)
    tblout, status = tmp_path / "hits.tbl", tmp_path / "status.tsv"
    result = subprocess.run(
        [
            sys.executable,
            str(SCRIPTS / "extensions/run_hmm_profile.py"),
            *("--query", query, "--profile", profile, "--tblout", tblout, "--status", status),
            *("--label", "pfam", "--threads", "2", *flags),
        ],
        capture_output=True,
        text=True,
        env=dict(os.environ, PATH=f"{bin_dir}{os.pathsep}{os.environ['PATH']}"),
    )
    return result, bin_dir / "argv.json", tblout, status, profile, query


def read(path):
    with Path(path).open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def test_setting_off_leaves_the_command_unchanged(tmp_path):
    result, argv, tblout, status, profile, query = search(tmp_path, [True, True])
    assert result.returncode == 0, result.stderr
    assert json.loads(argv.read_text()) == ["--cpu", "2", "--tblout", str(tblout), str(profile), str(query)]
    row = read(status)[0]
    assert row["reporting_threshold"].startswith("hmmsearch default: sequence E-value <= 10")
    assert (
        row["family_assignment"].startswith("none: no --cut_ga") and row["gathering_cutoff"] == "not_applied"
    )
    out = tmp_path / "summary.tsv"
    summary.hmm("pfam", tblout, status, out)
    assert read(out)[0]["report_term"] == "similarity_hit (reporting_threshold); not a family assignment"


def test_setting_on_with_ga_passes_cut_ga_and_records_the_threshold(tmp_path):
    result, argv, tblout, status, profile, query = search(tmp_path, [True, True], "--cut-ga")
    assert result.returncode == 0, result.stderr
    assert json.loads(argv.read_text()) == [
        *("--cpu", "2", "--cut_ga", "--tblout", str(tblout), str(profile), str(query))
    ]
    row = read(status)[0]
    assert row["reporting_threshold"].startswith(
        "hmmsearch --cut_ga: the gathering cutoff (GA) of each profile"
    )
    assert "gathering cutoff (--cut_ga) applied" in row["family_assignment"]
    assert row["gathering_cutoff"] == "applied"
    out, manifest = tmp_path / "summary.tsv", tmp_path / "manifest.tsv"
    summary.hmm("pfam", tblout, status, out)
    term = "similarity_hit (reporting_threshold); meets the profile's gathering cutoff (--cut_ga)"
    assert read(out)[0]["report_term"] == term
    summary.hmm_manifest(["pfam"], [out], [status], manifest)
    entry = read(manifest)[0]
    assert entry["gathering_cutoff"] == "applied" and entry["report_term"] == term
    assert entry["reporting_threshold"] == row["reporting_threshold"]


@pytest.mark.parametrize("with_ga", [[True, False], [False]])
def test_setting_on_without_ga_stops_before_the_search_with_cfg019(tmp_path, with_ga):
    result, argv, _, status, _, _ = search(tmp_path, with_ga, "--cut-ga")
    assert result.returncode != 0
    assert "[CFG019]" in result.stderr and "GA (gathering cutoff) line" in result.stderr
    assert not argv.exists() and not status.exists()


def test_a_status_written_before_the_column_is_read_as_not_recorded(tmp_path):
    status = tmp_path / "old.status.tsv"
    status.write_text("database\tstatus\tfamily_assignment\npfam\tcompleted\tnone\n")
    hits, out, manifest = tmp_path / "hits.tbl", tmp_path / "summary.tsv", tmp_path / "manifest.tsv"
    hits.write_text(TBLOUT)
    summary.hmm("pfam", hits, status, out)
    summary.hmm_manifest(["pfam"], [out], [status], manifest)
    assert read(manifest)[0]["gathering_cutoff"] == "not_recorded"
    assert read(out)[0]["report_term"].endswith("not a family assignment")


def context(tmp_path, **parameters):
    config = fixtures.make_config(
        tmp_path,
        "functional_annotation",
        {"diamond_databases": ["custom"], "hmm_profiles": ["hmm"], **parameters},
    )
    return load_context(config, ROOT)


def test_control_checks_a_present_profile_file_when_the_setting_is_on(tmp_path):
    good, bad = (
        profile_file(tmp_path / "good.hmm", [True, True]),
        profile_file(tmp_path / "bad.hmm", [True, False]),
    )
    ctx = context(tmp_path, hmm_gathering_cutoff=True)
    assert ctx.hmm_gathering_cutoff([str(good)]) is True
    with pytest.raises(ConfigError, match="1 of 2 profiles have a GA") as caught:
        ctx.hmm_gathering_cutoff([str(good), str(bad)])
    assert caught.value.code == "CFG019"
    assert ctx.hmm_gathering_cutoff([str(tmp_path / "not_there.hmm"), str(tmp_path / "hmm")]) is True


def test_control_does_not_read_profiles_when_the_setting_is_off(tmp_path):
    bad = profile_file(tmp_path / "bad.hmm", [False])
    assert context(tmp_path).hmm_gathering_cutoff([str(bad)]) is False


def test_the_setting_must_be_true_or_false(tmp_path):
    with pytest.raises(ConfigError) as caught:
        context(tmp_path, hmm_gathering_cutoff="yes").hmm_gathering_cutoff([])
    assert caught.value.code == "CFG006"


def test_default_is_off_and_cfg019_is_documented():
    defaults = yaml.safe_load((ROOT / "modules/functional_annotation/config.yaml").read_text())
    assert defaults["hmm_gathering_cutoff"] is False
    assert (
        "set modules.functional_annotation.hmm_gathering_cutoff to false"
        in errors.REGISTRY["CFG019"].next_step
    )
    assert "## CFG019" in (ROOT / "docs/usage/errors.md").read_text()


@pytest.mark.skipif(shutil.which("snakemake") is None, reason="Snakemake is not installed")
def test_check_refuses_a_profile_database_without_ga_before_a_run(tmp_path):
    profile_file(tmp_path / "hmm_file.hmm", [True, False])
    config = fixtures.make_config(
        tmp_path,
        "functional_annotation",
        {"diamond_databases": [], "hmm_profiles": ["hmm"], "hmm_gathering_cutoff": True},
    )
    databases = yaml.safe_load((tmp_path / "databases.yaml").read_text())
    databases["hmm"]["path"] = "hmm_file.hmm"
    (tmp_path / "databases.yaml").write_text(yaml.safe_dump(databases))
    result = subprocess.run(
        [sys.executable, str(ROOT / "scripts/pipeline.py"), "check", "--config", str(config)],
        capture_output=True,
        text=True,
    )
    assert result.returncode == 2, result.stdout + result.stderr
    assert "ERROR [CFG019]" in result.stderr and "NEXT:" in result.stderr


@pytest.mark.skipif(shutil.which("snakemake") is None, reason="Snakemake is not installed")
@pytest.mark.parametrize("setting", [False, True])
def test_rule_adds_the_flag_only_when_the_setting_is_on(tmp_path, setting):
    profile_file(tmp_path / "hmm_file.hmm", [True, True])
    config = fixtures.make_config(
        tmp_path,
        "functional_annotation",
        {"diamond_databases": [], "hmm_profiles": ["hmm"], "hmm_gathering_cutoff": setting},
    )
    databases = yaml.safe_load((tmp_path / "databases.yaml").read_text())
    databases["hmm"]["path"] = "hmm_file.hmm"
    (tmp_path / "databases.yaml").write_text(yaml.safe_dump(databases))
    result = subprocess.run(
        [
            shutil.which("snakemake"),
            *("-s", str(ROOT / "workflow/Snakefile"), "--configfile", str(config)),
            *("--directory", str(tmp_path), "--runtime-source-cache-path", str(tmp_path / ".cache")),
            *("--cores", "4", "--dry-run", "--printshellcmds", "--rerun-triggers", "mtime"),
        ],
        capture_output=True,
        text=True,
        timeout=120,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    commands = [line for line in result.stdout.splitlines() if "run_hmm_profile.py" in line]
    assert len(commands) == 1
    assert ("--cut-ga" in commands[0]) is setting
