"""Checks of this module’s established result files."""

from collections import Counter

from catalogs import membership
from verification.support import (
    VOTU_COLUMNS,
    done,
    failure,
    not_applicable,
    samples_or_reason,
    some,
    tsv_rows,
)

NO_CATALOG = "the run has no catalog: viral_catalog is not in the run and inputs.viral_catalog is not set"


def check_representatives(run):
    catalog = run.catalog
    if catalog is None:
        return not_applicable(NO_CATALOG)
    where = run.show(catalog.path)
    if catalog.problems:
        return done(f"{where}: not read", [failure(where, problem) for problem in catalog.problems])
    failures = []
    if catalog.repeated:
        reason = f"{len(catalog.repeated)} representative IDs appear more than once: {some(catalog.repeated)}"
        failures.append(failure(where, reason))
    if catalog.shared:
        groups = ["=".join(sorted(names)) for names in catalog.shared]
        reason = "vOTUs are told apart by their representative sequence (compare, audit V55), but"
        failures.append(failure(where, f"{reason} {len(groups)} sequences represent several: {some(groups)}"))
    return done(f"{where}: {len(catalog.records)} representatives", failures)


def votu_sources(run):
    """(file, vOTU IDs, problem) of every table of the run that names vOTUs."""
    sources = []
    for path in run.abundance_matrices() + run.imported_matrices():
        matrix = run.matrix(path)
        problem = None if matrix.header[:1] == ["vOTU"] else "the first column is not vOTU"
        sources.append((path, set(matrix.ids), problem))
    tables = [(module, path) for module in VOTU_COLUMNS for path in run.module_tables(module)]
    genes = run.external(run.parameter("result_summary", "extensions", "amg_genes"))
    if genes is not None and genes.is_file():
        tables.append(("amg_evidence", genes))
    for module, path in tables:
        columns, values = run.table(path)
        named = [column for column in VOTU_COLUMNS[module] if column in columns]
        if named:
            sources.append((path, set().union(*(values[column] for column in named)) - {""}, None))
    files = run.membership_files()
    if files is not None and files[0].is_file():
        try:
            heads = {representative for representative, _ in membership.read_clusters(files[0])}
        except ValueError:
            heads = set()  # membership_rules reports the unreadable table
        sources.append((files[0], heads, None))
    if files is not None and files[2] is not None and files[2].is_file():
        columns, rows = tsv_rows(files[2])
        sources.append((files[2], {row.get("representative_id") or "" for row in rows} - {""}, None))
    return sources


def check_votu_ids(run):
    catalog = run.catalog
    if catalog is None:
        return not_applicable(NO_CATALOG)
    if catalog.problems:
        reason = "the representatives cannot be read, so no vOTU ID was checked"
        return done("not checked", [failure(run.show(catalog.path), reason)])
    known = set(catalog.records)
    sources = votu_sources(run)
    if not sources:
        return not_applicable("no table of this run names vOTUs")
    failures = []
    for path, ids, problem in sources:
        where = run.show(path)
        if problem:
            failures.append(failure(where, problem))
        unknown = ids - known
        if unknown:
            reason = f"{len(unknown)} vOTU IDs are not representatives of {run.show(catalog.path)}"
            failures.append(failure(where, f"{reason}: {some(unknown)}"))
    return done(f"{len(sources)} tables checked against {len(known)} representatives", failures)


def check_membership(run):
    files = run.membership_files()
    if files is None:
        return not_applicable(
            "the run has no clusters and members: viral_catalog is not in the run and result_summary "
            "imports none"
        )
    clusters, members, pairs = files
    missing = [failure(run.show(path), "missing") for path in (clusters, members) if not path.is_file()]
    if missing:
        return done("not checked", missing)
    where, manifest_where = run.show(clusters), run.show(members)
    try:
        listed = membership.read_clusters(clusters)
    except ValueError as exc:
        return done("not checked", [failure(where, str(exc))])
    try:
        manifest = membership.read_manifest(members)
    except ValueError as exc:
        return done("not checked", [failure(manifest_where, str(exc))])
    failures = []
    try:
        membership.check(listed, manifest, where, manifest_where)
    except ValueError as exc:
        failures.append(failure(where, str(exc)))
    catalog = run.catalog
    if catalog is not None and not catalog.problems:
        alone = set(catalog.records) - {representative for representative, _ in listed}
        if alone:
            failures.append(
                failure(where, f"{len(alone)} representatives head no cluster line: {some(alone)}")
            )
    if pairs is not None:
        failures += membership_pairs(run, pairs, listed)
    count = sum(len(names) for _, names in listed)
    return done(
        f"{where}: {len(listed)} vOTUs, {count} members; {manifest_where}: {len(manifest)} rows", failures
    )


def membership_pairs(run, path, listed):
    """membership.tsv holds exactly the (representative, member) pairs of clusters.tsv."""
    if not path.is_file():
        return [failure(run.show(path), "missing")]
    columns, rows = tsv_rows(path)
    if not {"representative_id", "member_id"} <= set(columns):
        return [failure(run.show(path), "no representative_id and member_id columns")]
    found = Counter((row["representative_id"], row["member_id"]) for row in rows)
    expected = Counter((representative, member) for representative, names in listed for member in names)
    if found == expected:
        return []
    differ = [f"{a}->{b}" for a, b in (found - expected) + (expected - found)]
    return [failure(run.show(path), f"{len(differ)} pairs differ from clusters.tsv: {some(differ)}")]


def check_member_samples(run):
    files = run.membership_files()
    if files is None or not files[1].is_file():
        return not_applicable("the run has no member manifest (members.tsv)")
    samples, reason = samples_or_reason(run)
    if samples is None:
        return reason
    columns, rows = tsv_rows(files[1])
    where = run.show(files[1])
    column = next((name for name in membership.SAMPLE_COLUMNS if name in columns), None)
    if column is None:
        return done("not checked", [failure(where, "no sample_id or sample column")])
    counts = Counter(row.get(column) or "" for row in rows)
    unknown = set(counts) - samples - {""}
    failures = [failure(where, f"{column} values that are not samples: {some(unknown)}")] if unknown else []
    unattributed = f"{counts['']} of no sample (inputs.viral_candidates, audit V50)"
    return done(f"{where}: {len(rows)} members, {unattributed}", failures)
