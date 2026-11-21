"""Dispatch existing report readers from their module declarations."""

from dataclasses import dataclass, field
from pathlib import Path

from control.module_hooks import load_hooks
from control.owner_declarations import ordered_owner_data
from lib.feature_products import name_ok
from lib.states import EMPTY_CANDIDATES
from lib.tables import read_tsv
from retained_inputs import NATIVE_TABLE_COLUMNS, RetainedInputs

REPO = Path(__file__).resolve().parents[3]


@dataclass
class RetainedRead:
    binding: RetainedInputs
    catalog: str
    lengths: dict
    states: dict
    origins: dict
    identity: float
    coverage: float
    phabox_fallback: bool
    loaded: dict = field(default_factory=dict)
    views: dict = field(default_factory=lambda: {"imgvr_metadata": {}})
    metadata: dict = field(default_factory=dict)

    @property
    def inputs(self):
        return self.binding.sources

    @property
    def bundles(self):
        return self.binding.bundles

    @property
    def expected(self):
        return self.lengths.keys()

    def load_table(self, role, read, *, empty_header=()):
        path = Path(self.inputs[role])
        if role in self.binding.named:
            required = NATIVE_TABLE_COLUMNS[role]
            if self.states[role] == EMPTY_CANDIDATES:
                header, rows = read_tsv(path)
                if rows or (header != empty_header and not set(required) <= set(header)):
                    raise ValueError(f"{role}: empty_candidates disagrees with the named native table")
                return
        if self.states[role] != EMPTY_CANDIDATES:
            if role in self.binding.named:
                _, rows = read_tsv(path, required)
                key = required[0]
                if any(not row[key].strip() for row in rows):
                    raise ValueError(f"{path}: blank {key} in {role} input")
            self.loaded[role] = read(path)


def callback(owner, name):
    directory = (REPO / "modules" / owner).resolve()
    path = (directory / "scripts/read_retained_summary.py").resolve()
    if (
        not name_ok(name)
        or not directory.is_relative_to(REPO / "modules")
        or not path.is_relative_to(directory)
    ):
        raise ValueError(f"{owner}: invalid retained summary reader")
    return getattr(load_hooks(path), name)


def read_sources(context):
    for owner, record in ordered_owner_data(REPO, "legacy_summary_readers").values():
        sources = record.get("sources")
        if not isinstance(sources, list) or not sources or not all(map(name_ok, sources)):
            raise ValueError(f"{owner}: a retained reader must declare its inputs")
        if context.inputs.keys() & set(sources):
            callback(owner, record["reader"])(context)
    for name, rows in context.loaded.items():
        extra = set(rows) - context.expected
        if extra:
            raise ValueError(f"{name} references unknown catalog IDs: {sorted(extra)[:10]}")
    return context.loaded, context.views


def derived_fields():
    return [
        (view, callback(owner, record["reader"]))
        for view, (owner, record) in ordered_owner_data(REPO, "legacy_summary_derivations").items()
    ]
