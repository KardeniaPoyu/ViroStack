"""Native Snakemake flags after `--` reach Snakemake; only result-rewriting ones are refused."""

import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from control.config import ConfigError  # noqa: E402
from control.native import REFUSED, check_native, split_native  # noqa: E402


def test_split_at_the_first_double_dash():
    assert split_native(["run", "--config", "c.yaml"]) == (["run", "--config", "c.yaml"], [])
    assert split_native(["run", "--", "--until", "r", "--", "x"]) == (["run"], ["--until", "r", "--", "x"])


@pytest.mark.parametrize(
    "native",
    [
        ["--until", "stage_reads"],
        ["--retries", "2"],
        ["--rerun-triggers", "mtime"],
        ["--show-failed-logs"],
    ],
)
def test_useful_flags_pass(native):
    assert check_native(native) == native


@pytest.mark.parametrize("flag", sorted({spelling for spellings in REFUSED for spelling in spellings}))
def test_refused_flags_name_an_alternative(flag):
    with pytest.raises(ConfigError) as error:
        check_native([f"{flag}=x" if flag.startswith("--") else flag])
    assert error.value.code == "RUN008" and "instead:" in str(error.value)


def test_cli_refuses_forcerun_and_native_flags_on_status(tmp_path):
    pipeline = [sys.executable, str(ROOT / "scripts/pipeline.py")]
    refused = subprocess.run(
        [*pipeline, "plan", "--config", str(tmp_path / "c.yaml"), "--", "--forcerun", "qc_reads"],
        capture_output=True,
        text=True,
    )
    assert refused.returncode == 2 and "RUN008" in refused.stderr
    misplaced = subprocess.run(
        [*pipeline, "status", "--run", str(tmp_path), "--", "--until", "x"], capture_output=True, text=True
    )
    assert misplaced.returncode == 2 and "only with plan, run, resume and add" in misplaced.stderr


def test_reference_documents_every_refused_flag():
    text = (ROOT / "skills/virome-use/references/snakemake-native.md").read_text()
    missing = [spellings[0] for spellings in REFUSED if f"`{spellings[0]}`" not in text]
    assert missing == []


@pytest.mark.parametrize("word", ["--forceal", "--touc", "-nF", "--no-hooks", "--omit-from=x", "--ii"])
def test_abbreviations_bundles_and_hook_skipping_are_refused(word):
    with pytest.raises(ConfigError):
        check_native([word], "plan")


def test_report_only_flags_work_on_plan_only():
    assert check_native(["--dry-run", "--rulegraph"], "plan") == ["--dry-run", "--rulegraph"]
    for command in ("run", "resume", "add"):
        with pytest.raises(ConfigError, match="only reports"):
            check_native(["--summary"], command)


def test_stage_and_native_until_together_are_refused(tmp_path):
    result = subprocess.run(
        [sys.executable, str(ROOT / "scripts/pipeline.py"), "plan", "--config", str(tmp_path / "c.yaml")]
        + ["--stage", "reads", "--", "--until", "x"],
        capture_output=True,
        text=True,
    )
    assert result.returncode == 2 and "either --stage or a native --until" in result.stderr
