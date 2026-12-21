"""A module that reads typed products is compared together with the modules that produce them."""

import json

import pytest
from test_extend import ROOT, release  # noqa: F401  (sets sys.path)
from test_extend_annotation_layer import SOURCE_MODULES, AnnotatedWorld

from control.config import load_context  # noqa: E402
from control.identity import IdentityError, begin_attempt, finish_attempt  # noqa: E402
from control.products import record_products  # noqa: E402
from control.release import verify_release  # noqa: E402
from control.reuse_table import load_table  # noqa: E402
from control.status import code_digest  # noqa: E402
from lib.states import write_status  # noqa: E402

READER = "taxonomy_consensus"
ANNOTATION = {"enabled": True, "parameters": {"tools": {"imgvr": True, "genomad": True}}}
MODULES = SOURCE_MODULES | {"viral_annotation": ANNOTATION, READER: {"enabled": True}}


class TypedWorld(AnnotatedWorld):
    """The source run also finished a module whose only inputs are products of other modules."""

    def write_config(self, name, run, modules, inputs=None):
        if name != "old.yaml":
            return super().write_config(name, run, modules, inputs)
        return super(AnnotatedWorld, self).write_config(name, run, MODULES, inputs)

    def identity(self, ctx):
        identity = super().identity(ctx)
        identity["modules"] = {name: ctx.config["modules"][name] for name in MODULES}
        identity["code"] = code_digest(verify_release(self.release)["files"])
        return identity

    def build_source(self, state, catalog_state):
        super().build_source(state, catalog_state)
        ctx = load_context(self.old_config, ROOT)
        attempt = begin_attempt(self.run, self.identity(ctx), ctx.config, self.release)
        folder = self.run / "results" / READER
        folder.mkdir(parents=True, exist_ok=True)
        (folder / "taxonomy.tsv").write_text("vOTU\tsource\nv1\tgenomad\n")
        write_status(folder / "status.json", "completed")
        record_products(ctx, [folder / "taxonomy.tsv", folder / "status.json"])
        finish_attempt(self.run, attempt, state)

    def kept(self, modules=None, inputs=None):
        summary = {"enabled": True, "parameters": {"feature_products": [f"{READER}.taxonomy"]}}
        config = self.new_config((modules or MODULES) | {"result_summary": summary}, inputs)
        try:
            text = "\n".join(self.extend(dry_run=True, config=config))
        except IdentityError as refused:  # nothing at all could be kept
            assert READER in str(refused)
            return ""
        return text.partition("Kept, not computed again")[2].partition("\n\n")[0]


@pytest.fixture
def typed(tmp_path, release):  # noqa: F811
    return TypedWorld(tmp_path, release)


def test_an_unchanged_reader_is_kept(typed):
    assert READER in typed.kept()


def test_a_changed_producer_is_not_hidden_from_its_reader(typed):
    changed = {"enabled": True, "parameters": {"tools": {"imgvr": False, "genomad": True}}}
    assert READER not in typed.kept(MODULES | {"viral_annotation": changed})


def test_another_catalog_is_not_hidden_from_its_reader(typed):
    other = typed.project / "other.fna"
    other.write_text(">other\nACGTTTTT\n")
    modules = MODULES | {"viral_catalog": {"enabled": False}}
    assert READER not in typed.kept(modules, {"viral_catalog": str(other)})


def test_every_typed_provider_is_upstream():
    table = load_table(ROOT)
    assert {"viral_catalog", "viral_annotation", "phabox"} <= set(table[READER].upstream)
    assert READER not in table[READER].upstream
    assert json.dumps(table["phabox"].upstream) == json.dumps(
        ["viral_catalog", *table["viral_catalog"].upstream]
    )
