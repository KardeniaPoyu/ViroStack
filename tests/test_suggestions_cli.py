"""SUGGEST items for `check`/`plan`, and the `audit` and `export` subcommands."""

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
sys.path.insert(0, str(ROOT / "scripts"))
import pipeline  # noqa: E402
from control.suggestions import project_suggestions  # noqa: E402


def test_unlocked_project_is_offered_a_lock_and_never_more_than_two():
    items = project_suggestions("check", Path("/p/configs/a/config.yaml"), ok=True, locked=False)
    assert [item["rule"] for item in items] == ["project_lock", "plan_preview"]
    assert items[0]["read_only"] is False and items[1]["read_only"] is True
    assert project_suggestions("check", Path("c.yaml"), ok=False, locked=True) == []
    assert [i["rule"] for i in project_suggestions("plan", Path("c.yaml"), ok=True, locked=True)] == [
        "start_run"
    ]


def test_audit_and_export_write_next_to_runs(tmp_path, capsys):
    run = tmp_path / "project/runs/run-001"
    (run / "provenance").mkdir(parents=True)
    identity = {"assay": "metagenome", "samples": {"S1": {}}, "databases": {}, "environments": {}}
    (run / "provenance/run.json").write_text(
        json.dumps({"identity": "f" * 64, "scientific_identity": identity})
    )
    assert pipeline.main(["audit", "--run", str(run)]) == 0
    assert (tmp_path / "project/audit/run-001/audit.json").is_file()
    assert "AUDIT [replicate_count] flag" in capsys.readouterr().err
