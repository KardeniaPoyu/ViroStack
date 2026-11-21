import importlib.util
import json
import sys
from hashlib import sha256
from pathlib import Path

import pytest

spec = importlib.util.spec_from_file_location(
    "compare_baseline", Path(__file__).resolve().parents[1] / "scripts/compare_baseline.py"
)
baseline = importlib.util.module_from_spec(spec)
spec.loader.exec_module(baseline)


def test_new_product_allowance_cannot_mask_changed_or_missing_artifacts():
    rows = baseline.differences(
        {"old.tsv": "same", "removed.tsv": "gone", "changed.tsv": "before"},
        {"old.tsv": "same", "changed.tsv": "after", "new.tsv": "new", "also.json": "new"},
        ["*.tsv"],
    )
    assert {path: state for path, state, _, _ in rows} == {
        "old.tsv": "equal",
        "removed.tsv": "missing",
        "changed.tsv": "changed",
        "new.tsv": "declared-new",
        "also.json": "unexpected-new",
    }


def test_approval_accepts_only_the_documented_correction():
    expected = {"corrected.tsv": "before", "deleted.tsv": "present", "other.tsv": "unchanged"}
    approved = {
        "corrected.tsv": {"baseline_sha256": "before", "current_sha256": "fixed"},
        "deleted.tsv": {"baseline_sha256": "present", "current_sha256": "replacement"},
    }
    for current, state in (
        ("fixed", "declared-change"),
        ("before", "declared-change-mismatch"),
        ("different", "declared-change-mismatch"),
    ):
        actual = {"corrected.tsv": current, "other.tsv": "changed"}
        rows = baseline.differences(expected, actual, [], approved)
        assert {path: result for path, result, _, _ in rows} == {
            "corrected.tsv": state,
            "deleted.tsv": "missing",
            "other.tsv": "changed",
        }


def test_missing_candidate_products_do_not_discard_completed_lane(tmp_path):
    cases = [{"name": "first", "products": ["tables/*.tsv"]}, {"name": "second", "products": ["*.tsv"]}]
    output = tmp_path / "first/tables/kept.tsv"
    output.parent.mkdir(parents=True)
    output.write_bytes(b"sample\tvalue\ns1\t0\n")
    assert baseline.collect(tmp_path, cases, strict=False) == {
        "first/tables/kept.tsv": sha256(output.read_bytes()).hexdigest()
    }
    with pytest.raises(ValueError, match="No comparison products for second"):
        baseline.collect(tmp_path, cases, strict=True)


def test_replay_ignores_adapters_for_omitted_cases(tmp_path):
    manifest = tmp_path / "adapters.json"
    baseline.document(
        manifest, {"cases": {"first": {"driver": {"file": "unavailable.py", "sha256": "0" * 64}}}}
    )
    known = {"first", "second"}
    runners = {"driver": "frozen"}
    substitutions, _, _ = baseline.replay_adapters(manifest, runners, known, {"second"})
    assert substitutions == {}
    with pytest.raises(ValueError, match="Replay adapter differs"):
        baseline.replay_adapters(manifest, runners, known, known)


def test_failed_launch_remains_visible_next_to_completed_product(tmp_path):
    fake = {"name": "failed", "argv": [str(tmp_path / "absent-program")]}
    ok = {"name": "passed", "argv": [sys.executable, "-c", "print(7)"]}
    failed = baseline.run_case(fake, tmp_path, tmp_path, tmp_path)
    assert failed == ("failed", 1)
    assert "Could not launch" in (tmp_path / "failed.stderr.log").read_text()
    assert baseline.run_case(ok, tmp_path, tmp_path, tmp_path) == ("passed", 0)
    dest = tmp_path / "differences.tsv"
    baseline.write_differences(dest, [("out.tsv", "equal", "a", "a")], [failed])
    text = dest.read_text()
    assert "out.tsv\tequal\ta\ta" in text and "failed\texecution-failed:1" in text


@pytest.mark.parametrize("pattern", ["../secret.tsv", "/private/tmp/secret.tsv"])
def test_manifest_products_cannot_escape_case(tmp_path, pattern):
    path = tmp_path / "replay.json"
    baseline.document(
        path,
        {
            "schema_version": 1,
            "runner_files": [],
            "cases": [{"name": "case", "argv": ["true"], "products": [pattern]}],
        },
    )
    with pytest.raises(ValueError, match="Invalid product pattern"):
        baseline.case_specs(path)


@pytest.mark.parametrize("corrected", [False, True])
def test_selected_case_records_omitted_cases_and_preserves_full_index(tmp_path, monkeypatch, corrected):
    gold = tmp_path / "baseline"
    gold.mkdir()
    cases = []
    for name in ("first", "second"):
        folder = gold / name
        folder.mkdir()
        (folder / "product.tsv").write_text("constant\n")
        candidate = "corrected\n" if corrected and name == "second" else "constant\n"
        cases.append(
            {
                "name": name,
                "argv": [
                    sys.executable,
                    "-c",
                    "from pathlib import Path; import sys\n"
                    f"p = Path(sys.argv[1]); p.mkdir(); (p / 'product.tsv').write_text({candidate!r})",
                    "{output}",
                ],
                "products": ["*.tsv"],
            }
        )
    baseline.document(gold / "replay.json", {"schema_version": 1, "runner_files": [], "cases": cases})
    monkeypatch.setattr(baseline, "resolve_revision", lambda revision: "pinned")
    assert baseline.main(["--baseline", str(gold), "--record"]) == 0
    raw_index = (gold / "hashes.json").read_bytes()

    def checkout(_revision, path):
        path.mkdir()
        return "candidate"

    monkeypatch.setattr(baseline, "checkout_revision", checkout)
    out = tmp_path / "replay"
    args = ["--baseline", str(gold), "--output", str(out), "--case", "second"]
    changes = {}
    if corrected:
        changes["second/product.tsv"] = {
            "baseline_sha256": sha256(b"constant\n").hexdigest(),
            "current_sha256": sha256(b"corrected\n").hexdigest(),
            "reason": "Fixture reproduces a corrected output",
        }
        manifest = tmp_path / "approved.json"
        baseline.document(manifest, changes)
        args += ["--approved-changes", str(manifest)]
    assert baseline.main(args) == 0
    assert (gold / "hashes.json").read_bytes() == raw_index
    revision = json.loads((out / "revision.json").read_text())
    assert revision["omitted_cases"] == ["first"]
    assert revision.get("approved_changes", {}) == changes
    state = "declared-change" if corrected else "equal"
    assert f"second/product.tsv\t{state}" in (out / "differences.tsv").read_text()
    assert not (out / "first").exists()


def test_controller_relocates_pinned_python_command_without_rewriting_case(tmp_path):
    missing = tmp_path / "expired" / "python"
    case = {"name": "relocated", "argv": [str(missing), "-c", "print('replay')"]}
    assert baseline.run_case(case, tmp_path, tmp_path, tmp_path, controller=Path(sys.executable)) == (
        "relocated",
        0,
    )
    assert case["argv"][0] == str(missing)
    assert (tmp_path / "relocated.stdout.log").read_text() == "replay\n"
