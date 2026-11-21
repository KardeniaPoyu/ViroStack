"""Checks of this module’s established result files."""

from verification.support import NO_VALUE, done, failure, integer, not_applicable, some, tsv_rows


def quality_regions(path):
    """(regions, problems) of one viral_quality decisions.tsv against its first CheckV pass.

    Coordinates are 1-based and inclusive (CheckV's START-END/LENGTH); the parent's length is its
    contig_length in quality_summary.tsv of the same folder."""
    lengths = {}
    quality = path.with_name("quality_summary.tsv")
    if quality.is_file():
        lengths = {
            row.get("contig_id") or "": integer(row.get("contig_length")) for row in tsv_rows(quality)[1]
        }
    columns, rows = tsv_rows(path)
    needed = {"contig_id", "parent_contig_id", "region_start", "region_end"}
    if rows and not needed <= set(columns):
        return 0, [f"no {', '.join(sorted(needed - set(columns)))} column"]
    problems = []
    for row in rows:
        name, parent = row["contig_id"], row["parent_contig_id"]
        start, end, total = integer(row["region_start"]), integer(row["region_end"]), lengths.get(parent)
        if total is None:
            problems.append(f"{name}: parent {parent} has no contig_length in quality_summary.tsv")
        elif start is None or end is None or not 1 <= start <= end <= total:
            span = f"{row['region_start']}-{row['region_end']}"
            problems.append(f"{name}: region {span} is not within its parent {parent} (1-{total})")
        elif (row.get("coordinates") or "").strip() not in ("", f"{start}-{end}/{total}"):
            problems.append(f"{name}: coordinates {row['coordinates']} but region {start}-{end}/{total}")
        elif "length" in row and integer(row["length"]) != end - start + 1:
            problems.append(f"{name}: length {row['length']} but region {start}-{end}")
    return len(rows), problems


def contamination_regions(path, lengths):
    """(regions, problems) of catalog_quality's CheckV contamination.tsv: every region_coords_bp span
    lies within contig_length, which is the representative's length."""
    problems, count = [], 0
    for row in tsv_rows(path)[1]:
        contig, total = row.get("contig_id") or "", integer(row.get("contig_length"))
        if contig in lengths and total != lengths[contig]:
            problems.append(
                f"{contig}: contig_length {row.get('contig_length')}, representative {lengths[contig]} bp"
            )
        spans = (row.get("region_coords_bp") or "").strip()
        for span in [] if spans in NO_VALUE else spans.split(","):
            count += 1
            low, _, high = span.partition("-")
            low, high = integer(low), integer(high)
            if total is None or low is None or high is None or not 1 <= low <= high <= total:
                problems.append(f"{contig}: region {span} is not within 1-{row.get('contig_length')}")
    return count, problems


def check_regions(run):
    failures, files, regions = [], 0, 0
    decisions = sorted((run.results / "viral_quality").glob("*/decisions.tsv"))
    if run.enabled("viral_quality") and not decisions:
        failures.append(failure("results/viral_quality", "viral_quality is in the run but no decisions.tsv"))
    tables = [(path, quality_regions) for path in decisions]
    contamination = run.results / "catalog_quality/contamination.tsv"
    if contamination.is_file():
        catalog = run.catalog
        lengths = catalog.records if catalog is not None else {}
        tables.append((contamination, lambda path: contamination_regions(path, lengths)))
    elif run.enabled("catalog_quality"):
        failures.append(failure(run.show(contamination), "missing (catalog_quality is in the run)"))
    if not tables and not failures:
        return not_applicable("no CheckV region table: viral_quality and catalog_quality are not in this run")
    for path, read in tables:
        count, problems = read(path)
        files, regions = files + 1, regions + count
        if problems:
            failures.append(
                failure(run.show(path), f"{len(problems)} regions break the rule: {some(problems)}")
            )
    return done(f"{regions} sequences or regions in {files} CheckV tables", failures)
