"""Dispatch existing report readers from their module declarations."""

from dataclasses import dataclass, field
from pathlib import Path

from control.module_hooks import load_hooks
from control.owner_declarations import ordered_owner_sources
from lib.feature_products import name_ok
from lib.states import EMPTY_CANDIDATES
from lib.tables import read_tsv
from retained_inputs import NATIVE_TABLE_COLUMNS, RetainedInputs, unread_source_message, unread_sources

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
    views: dict = field(default_factory=dict)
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


def callback(source, name):
    if not name_ok(name):
        raise ValueError(f"{source}: invalid retained summary reader")
    return getattr(load_hooks(source), name)


def read_sources(context):
    # A selected input with no reader would keep its producer's state but none of its rows (audit 2775f66).
    if unread := unread_sources(context.inputs):
        raise ValueError(unread_source_message(unread))
    for _, record, _, source in ordered_owner_sources(
        REPO, "legacy_summary_readers", "scripts/read_retained_summary.py"
    ):
        sources = record.get("sources")
        if not isinstance(sources, list) or not sources or not all(map(name_ok, sources)):
            raise ValueError(f"{source}: a retained reader must declare its inputs")
        if context.inputs.keys() & set(sources):
            callback(source, record["reader"])(context)
    for name, rows in context.loaded.items():
        extra = set(rows) - context.expected
        if extra:
            raise ValueError(f"{name} references unknown catalog IDs: {sorted(extra)[:10]}")
    return context.loaded, context.views


def derived_fields():
    return [
        (view, callback(source, record["reader"]))
        for view, record, _, source in ordered_owner_sources(
            REPO, "legacy_summary_derivations", "scripts/read_retained_summary.py"
        )
    ]


def build_retained_rows(context, layout):
    """Assemble the saved report rows in the compatibility layout's declared order."""
    loaded, views = read_sources(context)
    tables = {"loaded": loaded, "views": views}
    before = {
        name: tables[source].get(name, {})
        for name, source in layout["observations_before_derivations"].items()
    }
    after = {
        name: tables[source].get(name, {})
        for name, source in layout["observations_after_derivations"].items()
    }
    observations = {**before, **{name: {} for name in layout["derived_observations"]}, **after}
    prior_states, final_states = {}, {}
    for column, source in layout["source_states"].items():
        target = final_states if source in after else prior_states
        target[column] = context.states[source]

    derivations = derived_fields()
    rows = []
    for votu, length in sorted(context.lengths.items()):
        row = {layout["identifier"]: votu, "length": length}
        for records in before.values():
            row.update(records.get(votu, {}))
        for view, derive in derivations:
            cells = derive(context, row)
            if cells:
                row.update(cells)
                observations.setdefault(view, {})[votu] = cells
        for column, value in layout["annotation_defaults"].items():
            row.setdefault(column, value)
        row.update(prior_states)
        for records in after.values():
            row.update(records.get(votu, {}))
        row.update(final_states)
        rows.append(row)
    return observations, rows
