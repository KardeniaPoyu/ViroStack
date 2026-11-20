"""The DeepVirFinder protocol's upstream, licence and model checksums are stated once and agree."""

import fnmatch
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from control.dbguide import LICENCE_NOTES  # noqa: E402
from control.methods import DVF_PROTOCOL  # noqa: E402
from databases.manage import load_registry  # noqa: E402

COMMIT = "6bc7895b9f0cb99c352ffa234caefd04b299dc61"
REPO = "github.com/secdio/DeepVirFinder_protocol"
VENDOR = ROOT / "workflow/scripts/vendor/deepvirfinder"
SPEC = load_registry(ROOT / "resources/databases/registry.yaml")["dvf_models"]


def test_every_place_names_the_same_upstream_commit():
    places = [
        VENDOR / "README.md",
        ROOT / "docs/usage/resource-acquisition.md",
        ROOT / "skills/virome-use/references/database-install-guide.md",
        ROOT / "config/recipes/reads-to-votu-abundance.yaml",
    ]
    for path in places:
        text = path.read_text()
        assert COMMIT in text and REPO in text, path
    assert SPEC["homepage"].endswith(f"{REPO}/tree/{COMMIT}")
    assert COMMIT in LICENCE_NOTES["dvf_models"]
    assert COMMIT.startswith(re.search(r"commit ([0-9a-f]{7,40})", DVF_PROTOCOL).group(1))


def test_licence_is_stated_and_points_at_the_pinned_commit():
    # The licence text is not redistributed either: the README points at it in the pinned commit.
    assert not (VENDOR / "licence.md").exists()
    assert f"{REPO}/blob/{COMMIT}/licence.md" in (VENDOR / "README.md").read_text()
    for text in (SPEC["license"], LICENCE_NOTES["dvf_models"]):
        assert "USC-RL v1.0" in text and "non-commercial" in text


def test_checksums_cover_exactly_the_registry_files():
    lines = (VENDOR / "models.sha256").read_text().splitlines()
    names = []
    for line in lines:
        digest, name = line.split("  ", 1)
        assert re.fullmatch(r"[0-9a-f]{64}", digest), line
        names.append(name)
    assert len(names) == len(set(names)) == len(SPEC["expected"]) == 12
    for pattern in SPEC["expected"]:
        assert sum(fnmatch.fnmatch(name, pattern) for name in names) == 1, pattern
