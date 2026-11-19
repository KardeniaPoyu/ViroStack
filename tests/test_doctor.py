"""`doctor` reports every readiness problem at once; `init` writes the site card and plan once."""

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from control import doctor  # noqa: E402
from control.project_files import GITIGNORE, PLAN, SITE, SITE_TEMPLATE, write_project_files  # noqa: E402


def test_project_files_are_written_once_and_never_overwritten(tmp_path):
    assert {path.name for path in write_project_files(tmp_path)} == {SITE, PLAN, GITIGNORE}
    assert "virostack.lock" not in (tmp_path / GITIGNORE).read_text().split("\n", 2)[-1]
    (tmp_path / PLAN).write_text("my plan\n")
    assert write_project_files(tmp_path) == []
    assert (tmp_path / PLAN).read_text() == "my plan\n"


def test_unfilled_site_card_is_missing_with_each_field_named(tmp_path):
    (tmp_path / SITE).write_text(SITE_TEMPLATE)
    _, [finding] = doctor.load_site(tmp_path)
    assert finding.state == doctor.MISSING
    assert (
        "ssh_alias" in finding.detail
        and "slurm.account" in finding.detail
        and "paths.databases" in finding.detail
    )


def test_site_card_asks_for_the_run_mode_and_the_site_rules_behind_it(tmp_path):
    (tmp_path / SITE).write_text(SITE_TEMPLATE)
    _, [finding] = doctor.load_site(tmp_path)
    for field in ("max_user_jobs", "login_node_long_processes", "jobs_may_submit_jobs", "run_mode"):
        assert f"slurm.{field}" in finding.detail
    # The unfilled field is reported once, by load_site, not again by the run-mode check.
    assert doctor.check_run_mode({"scheduler": "slurm", "slurm": {"run_mode": "REPLACE"}}) == []


def test_run_mode_must_fit_the_site_rules():
    def state(slurm, scheduler="slurm"):
        [finding] = doctor.check_run_mode({"scheduler": scheduler, "slurm": slurm})
        return finding.state

    # A site where a job may not call sbatch cannot run the controller as a job.
    assert state({"run_mode": "controller-job", "jobs_may_submit_jobs": False}) == doctor.MISSING
    assert state({"run_mode": "login-controller", "jobs_may_submit_jobs": False}) == doctor.OK
    # A site that stops long login processes cannot keep the controller on the login node.
    assert state({"run_mode": "login-controller", "login_node_long_processes": False}) == doctor.MISSING
    assert state({"run_mode": "one-allocation", "login_node_long_processes": False}) == doctor.OK
    assert state({"run_mode": "mixed"}) == doctor.OK
    assert state({"run_mode": "nohup"}) == doctor.MISSING
    # A site card from before these fields: a warning that names the choice to make.
    assert state({"account": "a"}) == doctor.WARN
    assert doctor.check_run_mode({"scheduler": "local"}) == []
    assert doctor.check_run_mode({}) == []


def test_paths_and_prepared_databases_are_checked(tmp_path):
    root = tmp_path / "db"
    (root / "checkv/1.5").mkdir(parents=True)
    (root / "checkv/1.5/manifest.json").write_text("{}")
    (root / "genomad/1.7").mkdir(parents=True)
    site = {"paths": {"databases": str(root), "conda_prefix": str(tmp_path / "nope")}}
    states = {finding.item: finding.state for finding in doctor.check_paths(site)}
    assert states == {"paths.databases": doctor.OK, "paths.conda_prefix": doctor.MISSING}
    [found] = doctor.check_databases(site)
    assert found.state == doctor.OK and found.detail == "1 prepared: checkv/1.5"


def test_render_ends_every_problem_with_next_and_counts():
    lines = doctor.render(
        [
            doctor.Finding(doctor.OK, "python", "3.12"),
            doctor.Finding(doctor.MISSING, "conda", "not on PATH", "install it"),
        ]
    )
    assert "NEXT: install it" in lines[2] and lines[-1] == "1 missing, 0 warnings."


def test_old_conda_is_missing():
    class Result:
        stdout = "conda 23.1.0\n"

    finding = (
        doctor.check_conda(runner=lambda *args, **kwargs: Result()) if doctor.shutil.which("conda") else None
    )
    if finding is not None:
        assert finding.state == doctor.MISSING
    assert doctor.version_tuple("24.7.1") >= doctor.MIN_CONDA > doctor.version_tuple("23.1.0")
