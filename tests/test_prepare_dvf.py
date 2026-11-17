"""The DeepVirFinder script that runs is the pinned upstream file plus our patch, checked by SHA-256."""

import hashlib
import os
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts/catalogs"))
import prepare_dvf  # noqa: E402

VENDOR = ROOT / "workflow/scripts/vendor/deepvirfinder"
UPSTREAM = "a = 1\nb = 2\nc = 3\nd = 4\n"
PATCH = "--- a/x\n+++ b/x\n@@ -2,2 +2,3 @@\n b = 2\n-c = 3\n+c = 30\n+e = 5\n d = 4\n"


def sums(tmp_path, upstream, patched):
    path = tmp_path / "sums"
    digest = lambda text: hashlib.sha256(text.encode()).hexdigest()  # noqa: E731
    path.write_text(f"{digest(upstream)}  upstream\n{digest(patched)}  patched\n")
    return path


def test_patch_is_applied_and_checked(tmp_path):
    expected = "a = 1\nb = 2\nc = 30\ne = 5\nd = 4\n"
    (tmp_path / "up.py").write_text(UPSTREAM)
    (tmp_path / "p.patch").write_text(PATCH)
    out = tmp_path / "run/dvf.py"
    prepare_dvf.prepare(tmp_path / "up.py", tmp_path / "p.patch", sums(tmp_path, UPSTREAM, expected), out)
    assert out.read_text() == expected
    assert not os.access(out, os.W_OK)


def test_wrong_upstream_or_wrong_result_stops(tmp_path):
    (tmp_path / "up.py").write_text(UPSTREAM.replace("a = 1", "a = 9"))
    (tmp_path / "p.patch").write_text(PATCH)
    with pytest.raises(SystemExit, match="not the pinned upstream"):
        prepare_dvf.prepare(
            tmp_path / "up.py", tmp_path / "p.patch", sums(tmp_path, UPSTREAM, ""), tmp_path / "o"
        )
    (tmp_path / "up.py").write_text(UPSTREAM)
    with pytest.raises(SystemExit, match="patched dvf.py has SHA-256"):
        prepare_dvf.prepare(
            tmp_path / "up.py", tmp_path / "p.patch", sums(tmp_path, UPSTREAM, "x"), tmp_path / "o"
        )


def test_shipped_checksums_name_upstream_and_patched():
    assert set(prepare_dvf.read_checksums(VENDOR / "dvf.sha256")) == {"upstream", "patched"}
    assert not (VENDOR / "dvf.py").exists()  # the upstream script is not redistributed


@pytest.mark.skipif(
    not os.environ.get("VIROME_DVF_UPSTREAM"), reason="set VIROME_DVF_UPSTREAM to upstream dvf.py"
)
def test_real_upstream_gives_the_verified_script(tmp_path):
    out = tmp_path / "dvf.py"
    subprocess.run(
        [
            sys.executable,
            str(ROOT / "workflow/scripts/catalogs/prepare_dvf.py"),
            "--upstream",
            os.environ["VIROME_DVF_UPSTREAM"],
            "--patch",
            str(VENDOR / "viro-stack.patch"),
            "--checksums",
            str(VENDOR / "dvf.sha256"),
            "--output",
            str(out),
        ],
        check=True,
    )
