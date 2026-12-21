"""A post-deployment script is part of its environment's identity.

Snakemake runs ``NAME.post-deploy.sh`` after it creates environment NAME, and the script can install
software (vcontact3 installs vConTACT3 from a fixed source commit; dramv replaces DRAM's GenBank
exporter from a patch release).
The plan fingerprint, the reuse comparison and the smoke-test cache must all change when it changes.
"""

import hashlib
import importlib.util
import re
import sys
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from control.reuse_equiv import environment_files as reuse_environment_files  # noqa: E402
from control.smoke import environment_digest, load_spec  # noqa: E402

spec = importlib.util.spec_from_file_location("plan_fingerprint", ROOT / "scripts/plan_fingerprint.py")
pf = importlib.util.module_from_spec(spec)
sys.modules.setdefault("plan_fingerprint", pf)
spec.loader.exec_module(pf)


def test_plan_fingerprint_hashes_the_post_deploy_script():
    closure = pf.environment_closure([], ["vcontact3"])
    for name in ("vcontact3",):
        path = f"modules/gene_sharing/envs/{name}.post-deploy.sh"
        assert closure[path] == hashlib.sha256((ROOT / path).read_bytes()).hexdigest()


def test_module_content_sees_the_post_deploy_script_by_name():
    hashes = {
        "workflow/envs/dramv.yaml": "a",
        "workflow/envs/dramv.linux-64.pin.txt": "b",
        "workflow/envs/dramv.post-deploy.sh": "c",
        "workflow/envs/dramv-other.yaml": "d",
    }
    assert pf.environment_files(hashes, "dramv") == {
        ".yaml": "a",
        ".linux-64.pin.txt": "b",
        ".post-deploy.sh": "c",
    }


def test_reuse_compares_the_post_deploy_script():
    files = reuse_environment_files(ROOT, {"vcontact3", "catalog"})
    assert "modules/gene_sharing/envs/vcontact3.post-deploy.sh" in files
    assert "modules/gene_sharing/envs/vcontact3.yaml" in files
    assert not any(name.startswith("workflow/envs/catalog.post-deploy") for name in files)


def test_smoke_cache_changes_with_the_post_deploy_script(tmp_path):
    envs = tmp_path / "workflow/envs"
    envs.mkdir(parents=True)
    environment = envs / "tool.yaml"
    environment.write_text("dependencies: [tool]\n")
    commands = ["tool --version"]
    plain = environment_digest(environment, commands)
    deploy = envs / "tool.post-deploy.sh"
    deploy.write_text("pip install tool==1\n")
    first = environment_digest(environment, commands)
    deploy.write_text("pip install tool==2\n")
    assert len({plain, first, environment_digest(environment, commands)}) == 3


DEPLOY = ROOT / "workflow/envs/dramv.post-deploy.sh"


def test_plan_fingerprint_hashes_the_dramv_post_deploy_script():
    closure = pf.environment_closure([], ["dramv"])
    assert closure["workflow/envs/dramv.post-deploy.sh"] == hashlib.sha256(DEPLOY.read_bytes()).hexdigest()


def test_dramv_post_deploy_pins_the_patch_release_by_hash():
    text = DEPLOY.read_text()
    url = re.search(r"^url='([^']+)'", text, re.M).group(1)
    assert url.startswith("https://github.com/skitse/DRAM/releases/download/v1.4.6-virostack.1/")
    assert re.search(r"^sha256='[0-9a-f]{64}'$", text, re.M)
    assert "--no-deps" in text
    assert text.startswith("#!/bin/sh\n") and "set -eu" in text


def test_dramv_smoke_checks_the_patched_distribution():
    commands = " ".join(load_spec(ROOT)["dramv"])
    assert "1.4.6+virostack.1" in commands
    assert "seq_num=1" in commands


def test_dramv_environment_yaml_is_unchanged_by_the_patch():
    # The patch is installed by the post-deploy script only; Conda still installs bioconda's 1.4.6.
    dependencies = yaml.safe_load((ROOT / "workflow/envs/dramv.yaml").read_text())["dependencies"]
    assert "dram=1.4.6" in dependencies
