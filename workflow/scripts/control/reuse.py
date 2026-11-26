"""Decide which completed products of a source run a new run may reuse, and bind them read-only.

Reuse is explicit and conservative: a module is reused only when its products verify against the
source run's receipt, nothing else is writing to that run, and the new configuration asks for the
same module settings, inputs, databases and code. Anything else is reported with its reason and
left to the new run to compute.
"""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path

from control.config import ConfigError, Context, MODULES, resolve
from control.identity import IdentityError
from control.reuse_equiv import (
    code_files,
    code_reasons,
    contributed_reasons,
    is_rule_file,
    rule_reasons,
    database_reasons,
    global_reasons,
    input_reasons,
    routing_reasons,
    sample_reasons,
    selection_reasons,
    settings_reasons,
)
from control.reuse_source import Source, Verified, completion_problem, verify_product
from control.reuse_table import (
    Bind,
    FeaturePair,
    ModuleEntry,
    Product,
    feature_consumers,
    product_dependencies,
)
from lib.feature_products import UNAVAILABLE

Reason = tuple[str, str]
MISSING = object()


@dataclass(frozen=True)
class Assignment:
    bind: Bind
    value: str
    sample: str | None
    product: str


@dataclass(frozen=True)
class Reused:
    module: str
    product: str
    verified: Verified
    targets: tuple[str, ...]


@dataclass
class Decision:
    module: str
    reused: list[Reused] = field(default_factory=list)
    assignments: list[Assignment] = field(default_factory=list)
    reasons: list[Reason] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)
    # (old path, new path) of code files that only moved since the source run's release
    moved: list[tuple[str, str]] = field(default_factory=list)

    @property
    def accepted(self) -> bool:
        return not self.reasons and bool(self.assignments or self.reused)


@dataclass(frozen=True)
class Shared:
    """Checks that do not depend on the module: computed once."""

    reasons: tuple[str, ...]


def walk(value: object, path: tuple[str, ...]) -> object:
    for part in path:
        if not isinstance(value, dict) or part not in value:
            return MISSING
        value = value[part]
    return value


def current_value(ctx: Context, bind: Bind, sample: str | None) -> object:
    """What the new configuration holds at the bind's target, or MISSING when it does not apply."""
    if bind.kind == "sample_column":
        return ctx.sample_rows[sample].get(bind.column, "")
    if bind.kind == "input":
        return ctx.config["inputs"].get(bind.key, "")
    consumer = ctx.config["modules"][bind.module]
    if not consumer["enabled"]:
        return MISSING
    if bind.when_path and walk(consumer["parameters"], bind.when_path) != bind.when_equals:
        return MISSING
    value = walk(consumer["parameters"], bind.path)
    return None if value is MISSING else value


def bind_one(
    ctx: Context, bind: Bind, path: Path, sample: str | None, decision: Decision, product: str
) -> bool:
    """Plan one assignment; a consumer naming another file is a conflict, never overwritten."""
    current = current_value(ctx, bind, sample)
    if current is MISSING:
        return False
    if current and resolve(str(current), ctx.project) != path.resolve():
        text = f"{bind.target()} already names {current}, not the reusable product {path}"
        decision.reasons.append(("REU008", text))
        return False
    decision.assignments.append(Assignment(bind, str(path), sample, product))
    return True


def product_paths(product: Product, source: Source) -> list[tuple[str | None, str]]:
    if product.per_sample:
        return [(name, product.path.format(sample=name)) for name in source.samples]
    return [(None, product.path)]


def source_holds(source: Source, module: str, bind: Bind) -> bool:
    """A bind's `when_source` condition on the source run's effective settings of the reused module."""
    if not bind.source_path:
        return True
    return walk(source.effective, ("modules", module, "parameters", *bind.source_path)) == bind.source_equals


def plan_product(ctx: Context, source: Source, product: Product, decision: Decision) -> None:
    targets: list[str] = []
    verified: list[Verified] = []
    binds = [bind for bind in product.binds if source_holds(source, decision.module, bind)]
    for sample, relative in product_paths(product, source):
        bound = [
            bind for bind in binds if bind_one(ctx, bind, source.run / relative, sample, decision, product.id)
        ]
        if not bound:
            continue
        found, error = verify_product(source, relative)
        if found is None:
            decision.reasons.append(("REU004", error))
            return
        targets.extend(bind.target() for bind in bound)
        verified.append(found)
    for found in verified:
        decision.reused.append(Reused(decision.module, product.id, found, tuple(sorted(set(targets)))))
    if not verified:
        decision.notes.append(f"{product.id}: no enabled consumer in the new configuration")


def plan_feature(ctx: Context, source: Source, feature: FeaturePair, decision: Decision) -> None:
    qualified = f"{decision.module}.{feature.name}"
    consumers = [
        (owner, parameter)
        for owner, parameter in feature_consumers(ctx.repo)
        if owner in ctx.config["modules"]
        and ctx.enabled(owner)
        and qualified in ctx.module(owner).get(parameter, ())
    ]
    if not consumers:
        decision.notes.append(f"{qualified}: no enabled consumer in the new configuration")
        return
    targets = tuple(feature.target(decision.module, consumer=consumer) for consumer in consumers)
    verified = []
    for key, relative in feature.paths(decision.module).items():
        found, error = verify_product(source, relative)
        if found is None:
            decision.reasons.append(("REU004", f"{qualified}: {error}"))
            return
        if not found.path.is_file():
            decision.reasons.append(("REU004", f"{qualified}: expected a feature {key} file: {found.path}"))
            return
        verified.append(Reused(decision.module, f"{feature.name}.{key}", found, targets))
    decision.reused.extend(verified)


def selected_tool(source: Source, module: str, product: Product) -> bool:
    if not product.when_tool:
        return True
    tools = walk(source.effective["modules"].get(module, {}), ("parameters", "tools"))
    return isinstance(tools, dict) and bool(tools.get(product.when_tool))


def group_consumer(bind: Bind) -> tuple:
    """A consumer of a product group: the module (or bind kind) under one `when` condition, so the
    parts of a module that read different products (one part's TPM, another part's TPM and
    counts) are each checked for a complete group."""
    return (bind.module or bind.kind, bind.when_path, repr(bind.when_equals))


def consumer_name(consumer: tuple) -> str:
    name, when_path, when_equals = consumer
    return f"{name} ({'.'.join(when_path)} = {when_equals})" if when_path else name


def drop_incomplete_groups(entry: ModuleEntry, decision: Decision) -> None:
    """Products of one group are bound to one consumer together or not at all."""
    units: dict[tuple[str, tuple], set[str]] = {}
    for assignment in decision.assignments:
        for product in entry.products:
            if product.group and assignment.product == product.id:
                key = (product.group, group_consumer(assignment.bind))
                units[key] = units.get(key, set()) | {product.id}
    for (group, consumer), present in units.items():
        wanted = {
            p.id
            for p in entry.products
            if p.group == group and any(group_consumer(b) == consumer for b in p.binds)
        }
        if present != wanted:
            missing = ", ".join(sorted(wanted - present))
            decision.reasons.append(
                (
                    "REU008",
                    f"{group} needs {missing} for {consumer_name(consumer)} too; "
                    "it cannot be bound partially",
                )
            )


def equivalence_reasons(
    ctx: Context, source: Source, repo: Path, entry: ModuleEntry, shared: Shared, moved: list | None = None
) -> list[Reason]:
    chain = [entry.name, *entry.upstream]
    enabled = [name for name in chain if name in source.enabled_modules()]
    files, databases, helpers = code_files(repo, enabled)
    if entry.requires:
        dependencies = product_dependencies(repo)
        helpers.update(dependencies[kind][0] for kind in entry.requires)
    texts = list(shared.reasons)
    texts += settings_reasons(source, ctx, chain)
    texts += input_reasons(source, ctx, helpers)
    texts += selection_reasons(source, ctx, helpers)
    texts += database_reasons(source, ctx, databases)
    texts += contributed_reasons(source, repo, enabled)
    # Rule files are compared block by block per module (rule_reasons), the rest file by file, and the
    # shared input routing the rules call (Context methods, rule-file functions) by syntax tree.
    texts += code_reasons(source, repo, {f for f in files if not is_rule_file(f)}, moved)
    texts += rule_reasons(source, repo, enabled)
    texts += routing_reasons(source, repo, enabled)
    return [("REU007", text) for text in texts]


def decide(ctx: Context, source: Source, repo: Path, entry: ModuleEntry, shared: Shared) -> Decision:
    decision = Decision(entry.name)
    usable_empty = UNAVAILABLE if entry.features and not entry.products else ()
    problem = completion_problem(source, entry.name, usable_empty)
    if problem:
        decision.reasons.append(("REU003", problem))
        return decision
    decision.reasons += equivalence_reasons(ctx, source, repo, entry, shared, decision.moved)
    if decision.reasons:
        return decision
    for product in entry.products:
        if selected_tool(source, entry.name, product):
            plan_product(ctx, source, product, decision)
        else:
            decision.notes.append(f"{product.id}: tool not selected in the source run")
    for feature in entry.features:
        plan_feature(ctx, source, feature, decision)
    drop_incomplete_groups(entry, decision)
    if not decision.reasons and not decision.accepted:
        decision.reasons.append(("REU008", "no enabled consumer in the new configuration reads its products"))
    return decision


def shared_checks(ctx: Context, source: Source) -> Shared:
    return Shared(tuple(global_reasons(source, ctx) + sample_reasons(source, ctx)))


def requested_entries(table: dict[str, ModuleEntry], requested: list[str] | None) -> list[ModuleEntry]:
    names = requested or list(table)
    unknown = [name for name in names if name not in table]
    if unknown:
        known = ", ".join(sorted(table))
        kind = "not a module" if any(name not in MODULES for name in unknown) else "not reusable"
        raise ConfigError(f"{', '.join(unknown)}: {kind}; reusable modules: {known}", code="REU001")
    return [table[name] for name in names]


def decide_all(
    ctx: Context, source: Source, repo: Path, table: dict[str, ModuleEntry], requested: list[str] | None
) -> dict[str, Decision]:
    entries = requested_entries(table, requested)
    shared = shared_checks(ctx, source)
    decisions = {entry.name: decide(ctx, source, repo, entry, shared) for entry in entries}
    reject_conflicting_bindings(decisions)
    if requested:
        failed = {name: item for name, item in decisions.items() if not item.accepted}
        if failed:
            raise explicit_failure(failed)
    return decisions


def reject_conflicting_bindings(decisions: dict[str, Decision]) -> None:
    """Two selected products may share a destination only when they name the same file."""
    targets: dict[tuple[str, str | None], dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
    for name, decision in decisions.items():
        if not decision.accepted:
            continue
        for assignment in decision.assignments:
            key = (assignment.bind.target(), assignment.sample)
            targets[key][assignment.value].add(name)
    for (target, sample), paths in targets.items():
        if len(paths) < 2:
            continue
        location = f"{target}, sample {sample}" if sample is not None else target
        reason = ("REU008", f"Conflicting reusable products for {location}: {', '.join(sorted(paths))}")
        for name in set().union(*paths.values()):
            decisions[name].reasons.append(reason)


def refusal_error(code: str, message: str) -> IdentityError:
    """One literal construction per code, so the error registry can be audited statically."""
    if code == "REU003":
        return IdentityError(message, code="REU003")
    if code == "REU004":
        return IdentityError(message, code="REU004")
    if code == "REU007":
        return IdentityError(message, code="REU007")
    return IdentityError(message, code="REU008")


def explicit_failure(failed: dict[str, Decision]) -> IdentityError:
    lines = []
    for name, decision in failed.items():
        lines += [f"{name}: {text}" for _, text in decision.reasons] or [f"{name}: nothing to bind"]
    code = next((decision.reasons[0][0] for decision in failed.values() if decision.reasons), "REU008")
    return refusal_error(code, "Requested reuse refused:\n  " + "\n  ".join(lines))
