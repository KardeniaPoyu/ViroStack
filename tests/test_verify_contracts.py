"""`scripts/verify_contracts.py` checks a finished run against the four contracts of decision B5-D4
(goal audit-batch5 P5) and writes nothing.

The finished run is built as the workflow builds one wherever a step is plain Python: the catalog's
collect step, the CoverM and breadth_filtered aggregations, the default-policy copies and the summary
are the producers' own scripts. The tool outputs they read (CheckV tables, CoverM profiles, samtools
idxstats and coverage, aniclust's clusters) and the AMG gene table are written here, as the other tests
of finished runs do. The run passes every check; each broken fixture breaks one contract once and fails
exactly that check, with its file and reason; an empty catalog and an imported abundance set pass; a
run without the modules says "not applicable".
"""

import csv
import importlib.util
import json
import shutil
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

from retained_summary_test_support import retained_input_args

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "workflow/scripts"
spec = importlib.util.spec_from_file_location("verify_contracts", ROOT / "scripts/verify_contracts.py")
verify = importlib.util.module_from_spec(spec)
spec.loader.exec_module(verify)

SAMPLES = ("S1", "S2", "S3")  # S3 has reads, none of them on the catalog
C1, C2, C3 = "ACGTTGCAAC" * 6, "GGATCCTTAG" * 6, "TTTACCGGAA" * 6
# Per sample: (candidate, parent, region start, region end, sequence); c2_1 is a CheckV region of c2.
CANDIDATES = {
    "S1": [("c1", "c1", 1, 60, C1), ("c2_1", "c2", 11, 50, C2[10:50])],
    "S2": [("c1", "c1", 1, 60, C1), ("c3", "c3", 1, 60, C3)],
}
# Per sample and vOTU (V1, V2, V3): CoverM read count, TPM (summing to 1e6 before the breadth rule), RPKM,
# mean depth and covered fraction; V3 in S1 is below the 0.75 breadth, so S1's TPM sums to 800000 (R14).
PROFILES = {
    "S1": [
        (100, 500000, 9000, 5.0, 0.9),
        (50, 300000, 5000, 3.0, 0.8),
        (2, 200000, 3000, 0.1, 0.1),
    ],
    "S2": [
        (70, 700000, 8000, 4.0, 0.95),
        (0, 0, 0, 0, 0),
        (30, 300000, 4000, 2.0, 0.8),
    ],
    "S3": [(0, 0, 0, 0, 0)] * 3,
}
# Per sample and vOTU: primary alignments, samtools coverage percent and mean depth (breadth_filtered).
MAPPING = {
    "S1": [(100, 95.0, 5.0), (50, 92.0, 3.0), (2, 10.0, 0.1)],
    "S2": [(70, 99.0, 4.0), (0, 0.0, 0.0), (30, 91.0, 2.0)],
    "S3": [(0, 0.0, 0.0)] * 3,
}
COPIES = [
    "votu_counts_breadth_filtered.tsv",
    "votu_tpm.tsv",
    "votu_rpkm.tsv",
    "votu_mean_depth.tsv",
    "votu_reference_breadth_fraction.tsv",
    "sample_mapping_summary.tsv",
]
SUMMARY_FILES = {
    "counts": "votu_counts_breadth_filtered.tsv",
    "tpm": "votu_tpm.tsv",
    "rpkm": "votu_rpkm.tsv",
    "mean_depth": "votu_mean_depth.tsv",
}
MODULES = (
    "viral_quality",
    "viral_catalog",
    "viral_abundance",
    "result_summary",
    "amg_evidence",
    "catalog_quality",
)


def write(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return path


def tsv(path, header, rows):
    return write(path, "\n".join("\t".join(map(str, row)) for row in [header, *rows]) + "\n")


def read_rows(path):
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return list(reader.fieldnames), list(reader)


def write_rows(path, header, rows):
    tsv(path, header, [[row[column] for column in header] for row in rows])


def python(script, *args):
    done = subprocess.run(
        [sys.executable, str(SCRIPTS / script), *map(str, args)],
        capture_output=True,
        text=True,
    )
    assert done.returncode == 0, done.stderr + done.stdout


def status(path, state, **details):
    write(path, json.dumps({"output_schema_version": 1, "state": state, **details}) + "\n")


def viral_quality(results, candidates):
    for sample, rows in candidates.items():
        folder = results / "viral_quality" / sample
        parents = sorted({parent for _, parent, *_ in rows})
        header = ["contig_id", "contig_length", "provirus", "checkv_quality"]
        tsv(
            folder / "quality_summary.tsv",
            header,
            [[p, 60, "Yes" if p == "c2" else "No", "High"] for p in parents],
        )
        header = [
            "contig_id",
            "parent_contig_id",
            "length",
            "coordinates",
            "region_start",
            "region_end",
        ]
        decisions = [
            [
                name,
                parent,
                end - start + 1,
                "" if name == parent else f"{start}-{end}/60",
                start,
                end,
            ]
            for name, parent, start, end, _ in rows
        ]
        tsv(folder / "decisions.tsv", header, decisions)
        write(
            folder / "community.fna",
            "".join(f">{name}\n{sequence}\n" for name, *_, sequence in rows),
        )
        status(folder / "status.json", "succeeded" if rows else "no_candidates")


def viral_catalog(run, results, project, candidates):
    """The collect step's own members.tsv; aniclust's clusters and the finish step's files by hand."""
    folder = results / "viral_catalog"
    samples = {sample: str(results / "viral_quality" / sample / "community.fna") for sample in candidates}
    extra = []
    if any(candidates.values()):  # a global candidate of no sample (inputs.viral_candidates, audit V50)
        extra = [
            "--unattributed",
            write(project / "global_candidates.fna", f">g1\n{C3}\n"),
        ]
    command = [
        "--step",
        "collect",
        "--samples",
        json.dumps(samples),
        "--allseq",
        run / "work/viral_catalog/all.fna",
    ]
    command += [
        "--members",
        folder / "members.tsv",
        "--log",
        run / "logs/viral_catalog/collect.log",
        *extra,
    ]
    python("catalogs/build_catalog.py", *command)
    ids = {
        (row["sample_id"], row["original_id"]): row["joint_id"]
        for row in read_rows(folder / "members.tsv")[1]
    }
    clusters, sequences = {}, {}
    if ids:
        votus = ids["S1", "c1"], ids["S1", "c2_1"], ids["S2", "c3"]
        clusters = {
            votus[0]: [votus[0], ids["S2", "c1"]],
            votus[1]: [votus[1]],
            votus[2]: [votus[2], ids["", "g1"]],
        }
        sequences = dict(zip(votus, (C1, C2[10:50], C3)))
    write(
        folder / "clusters.tsv",
        "".join(f"{rep}\t{','.join(names)}\n" for rep, names in clusters.items()),
    )
    pairs = [[rep, name] for rep, names in clusters.items() for name in names]
    tsv(folder / "membership.tsv", ["representative_id", "member_id"], pairs)
    write(
        folder / "representatives.fna",
        "".join(f">{name} x\n{seq}\n" for name, seq in sequences.items()),
    )
    status(
        folder / "status.json",
        "succeeded" if clusters else "no_candidates",
        representative_count=len(clusters),
    )
    return list(sequences), sequences, ids


def viral_abundance(run, results, samples, votus, sequences):
    folder = results / "viral_abundance"
    catalog = results / "viral_catalog/representatives.fna"
    profiles = run / "work/viral_abundance/profiles"
    for sample in SAMPLES:
        header = [
            "Contig",
            *(f"{sample} {label}" for label in ("Read Count", "TPM", "RPKM", "Mean")),
        ]
        rows = [[votu, *PROFILES[sample][index]] for index, votu in enumerate(votus)]
        tsv(
            profiles / f"{sample}.primary.coverm.tsv",
            [*header, f"{sample} Covered Fraction"],
            rows,
        )
        mapping = folder / "mapping" / sample
        if not votus:
            status(mapping / "status.json", "no_candidates")
            continue
        lengths = [len(sequences[votu]) for votu in votus]
        stats = [(votu, length, *MAPPING[sample][i]) for i, (votu, length) in enumerate(zip(votus, lengths))]
        write(
            mapping / "idxstats.tsv",
            "".join(f"{v}\t{n}\t{r}\t0\n" for v, n, r, *_ in stats) + "*\t0\t0\t0\n",
        )
        header = [
            "#rname",
            "startpos",
            "endpos",
            "numreads",
            "covbases",
            "coverage",
            "meandepth",
            "meanbaseq",
        ]
        rows = [[v, 1, n, r, int(n * c / 100), c, d, 30] for v, n, r, c, d in stats]
        tsv(mapping / "coverage.tsv", header, rows)
        status(mapping / "status.json", "succeeded", counted_records="primary")
    command = [
        "--samples",
        samples,
        "--catalog",
        catalog,
        "--profiles",
        profiles,
        "--policy",
        "primary",
    ]
    command += [
        "--output",
        folder / "coverm_primary",
        "--log",
        run / "logs/viral_abundance/coverm.log",
    ]
    python("abundance/summarize.py", *command, "--breadth", "0.75")
    command = [
        "--samples",
        samples,
        "--catalog",
        catalog,
        "--mapping-dir",
        folder / "mapping",
    ]
    command += [
        "--output",
        folder / "breadth_filtered",
        "--min-reference-coverage-percent",
        "90",
    ]
    python("abundance/breadth_filtered.py", *command)
    tables = [folder / "coverm_primary" / name for name in COPIES]
    command = [
        "--tables",
        *tables,
        "--status",
        folder / "coverm_primary/status.json",
        "--output",
        folder,
    ]
    python("abundance/publish_default.py", "--policy", "primary", *command)


def finished_run(tmp_path, empty=False, imported=False):
    """A finished run of three samples with viral_quality, viral_catalog, viral_abundance (default CoverM
    primary), result_summary, amg_evidence and catalog_quality; ``imported``: result_summary joins an
    imported abundance set (result_summary.imports); ``empty``: no candidate, an empty catalog."""
    project = tmp_path / "project"
    run = project / "runs/run-001"
    results = run / "results"
    samples = project / ".workflow/configurations/c1/samples.tsv"
    tsv(samples, ["sample", "disease_state"], [[s, "healthy"] for s in SAMPLES])  # a metadata *_state column
    candidates = {sample: [] for sample in CANDIDATES} if empty else CANDIDATES
    viral_quality(results, candidates)
    votus, sequences, ids = viral_catalog(run, results, project, candidates)
    viral_abundance(run, results, samples, votus, sequences)
    folder = results / "viral_abundance/coverm_primary"
    matrices = {name: folder / file for name, file in SUMMARY_FILES.items()}
    imports = {}
    if imported:  # the same values, read from outside the run (relative to project.root)
        (project / "imports").mkdir()
        for name, file in SUMMARY_FILES.items():
            matrices[name] = shutil.copyfile(folder / file, project / "imports" / file)
            imports[name] = f"imports/{file}"
    members = {
        "members": results / "viral_catalog/members.tsv",
        "clusters": results / "viral_catalog/clusters.tsv",
    }
    sources = {name: str(path) for name, path in {**members, **matrices}.items()}
    # As the rule does: this run's own set is read with its policy folder's status, an imported set
    # with the policy records found next to its matrices (CTX.summary_abundance_markers).
    own_status = None if imported else str(folder / "status.json")
    command = [
        "--catalog",
        results / "viral_catalog/representatives.fna",
        *retained_input_args(sources, abundance_status=own_status),
    ]
    command += ["--metadata", samples, "--out", results / "result_summary"]
    python(ROOT / "modules/result_summary/scripts/retained_build.py", *command)
    header = [
        "scaffold",
        "gene_position",
        "evidence_tier",
        "abundance_policy",
        "positive_samples",
    ]
    tsv(
        results / "amg_evidence/genes.tsv",
        header,
        [] if empty else [[votus[0], 1, "review", "primary", "S1;S2"]],
    )
    status(results / "amg_evidence/status.json", "completed")
    spans = [
        ("NA", "NA"),
        ("viral", "1-40"),
        ("host,viral", "1-20,21-60"),
    ]  # CheckV contamination.tsv
    regions = [[votu, len(sequences[votu]), *span] for votu, span in zip(votus, spans)]
    header = ["contig_id", "contig_length", "region_types", "region_coords_bp"]
    tsv(results / "catalog_quality/contamination.tsv", header, regions)
    status(results / "catalog_quality/status.json", "succeeded")
    modules = {name: {"enabled": True, "parameters": {}} for name in MODULES}
    modules["viral_abundance"]["parameters"] = {
        "default_policy": "primary",
        "coverm_policies": ["primary"],
    }
    modules["result_summary"]["parameters"] = {
        "imports": imports,
        "extensions": {"amg_genes": None},
    }
    effective = {
        "schema_version": 1,
        "project": {"id": "study", "root": str(project)},
        "samples": str(samples),
        "run": {"directory": str(run)},
        "inputs": {},
        "modules": modules,
    }
    attempt = run / "provenance/attempts/a1"
    write(attempt / "effective-config.json", json.dumps(effective))
    write(
        attempt / "record.json",
        json.dumps({"attempt": "a1", "state": "succeeded", "started": "2026-11-20"}),
    )
    write(
        run / "provenance/run.json",
        json.dumps({"identity": "f" * 64, "scientific_identity": {}}),
    )
    return SimpleNamespace(run=run, project=project, results=results, votus=votus, ids=ids)


def snapshot(run):
    return {str(p.relative_to(run)): (p.stat().st_mtime_ns, p.stat().st_size) for p in sorted(run.rglob("*"))}


def results_by_check(report):
    return {item["check"]: item for item in report["checks"]}


def failing(report):
    return {item["check"] for item in report["checks"] if item["result"] == verify.FAIL}


def test_a_finished_run_meets_every_contract_and_nothing_is_written(tmp_path, capsys):
    fixture = finished_run(tmp_path)
    before = snapshot(fixture.run)
    assert verify.main(["--run", str(fixture.run)]) == 0
    assert verify.main(["--run", str(fixture.run), "--json"]) == 0
    assert snapshot(fixture.run) == before
    text, report = capsys.readouterr().out.split("\n{", 1)
    report = json.loads("{" + report)
    assert report["schema"] == "virostack.contracts/1" and report["summary"]["fail"] == 0
    checks = results_by_check(report)
    assert {name: item["result"] for name, item in checks.items()} == {
        name: "pass" for _, name, _ in verify.CHECKS
    }
    # the older words producers still write are read through lib/states.py and listed, not failed
    assert "succeeded -> completed" in checks["status_records"]["detail"]
    assert "1 of no sample" in checks["member_samples"]["detail"]  # the unattributed global candidate
    assert "3 TPM matrices" in checks["tpm_column_sums"]["detail"]  # breadth_filtered, CoverM, the copy
    for title in verify.CONTRACTS.values():
        assert title in text
    assert "PASS  tpm_column_sums" in text and "not scientific acceptance" in text


def add_row(path, *cells):
    with path.open("a") as handle:
        handle.write("\t".join(cells) + "\n")


def add_column(path, name, value):
    lines = path.read_text().splitlines()
    path.write_text("\n".join([f"{lines[0]}\t{name}", *(f"{line}\t{value}" for line in lines[1:])]) + "\n")


def set_cell(path, row_name, column, value):
    lines = [line.split("\t") for line in path.read_text().splitlines()]
    index = lines[0].index(column)
    for line in lines:
        if line[0] == row_name:
            line[index] = value
    path.write_text("".join("\t".join(line) + "\n" for line in lines))


def unknown_votu_in_matrix(fixture):
    add_row(
        fixture.results / "viral_abundance/breadth_filtered/votu_mean_depth.tsv",
        "vX",
        "0",
        "0",
        "0",
    )


def duplicated_member(fixture):
    clusters = fixture.results / "viral_catalog/clusters.tsv"
    lines = clusters.read_text().splitlines()
    lines[-1] += "," + fixture.ids["S2", "c1"]  # already a member of the first vOTU
    clusters.write_text("\n".join(lines) + "\n")


def extra_sample_column(fixture):
    add_column(
        fixture.results / "viral_abundance/breadth_filtered/votu_reference_breadth_percent.tsv",
        "S9",
        "0",
    )


def mixed_abundance_origins(fixture):
    """result_summary's TPM from elsewhere beside the run's own counts, RPKM and depth (audit V48)."""
    external = fixture.project / "elsewhere/votu_tpm.tsv"
    external.parent.mkdir()
    shutil.copyfile(fixture.results / "viral_abundance/coverm_primary/votu_tpm.tsv", external)
    sources = fixture.results / "result_summary/sources.tsv"
    header, rows = read_rows(sources)
    for row in rows:
        if row["source"] == "tpm":
            row.update(origin="imported", path=str(external))
    write_rows(sources, header, rows)


def tpm_column_does_not_sum(fixture):
    set_cell(
        fixture.results / "viral_abundance/breadth_filtered/votu_tpm.tsv",
        fixture.votus[0],
        "S1",
        "500000",
    )


def region_outside_its_parent(fixture):
    decisions = fixture.results / "viral_quality/S1/decisions.tsv"
    set_cell(decisions, "c2_1", "region_end", "70")
    set_cell(decisions, "c2_1", "coordinates", "11-70/60")


def non_public_status_word(fixture):
    status(fixture.results / "viral_quality/S1/status.json", "done")


def older_word_in_a_summary_table(fixture):
    annotation = fixture.results / "result_summary/annotation.tsv"
    set_cell(annotation, fixture.votus[0], "genomad_state", "provided")


def summary_sources_missing(fixture):
    (fixture.results / "result_summary/sources.tsv").unlink()


BREAKS = [
    (
        unknown_votu_in_matrix,
        "votu_ids_known",
        "viral_abundance/breadth_filtered/votu_mean_depth.tsv",
        "vX",
    ),
    (
        duplicated_member,
        "membership_rules",
        "viral_catalog/clusters.tsv",
        "listed more than once",
    ),
    (
        extra_sample_column,
        "matrix_sample_columns",
        "breadth_filtered/votu_reference_breadth_percent.tsv",
        "S9",
    ),
    (
        mixed_abundance_origins,
        "summary_abundance_set",
        "result_summary/sources.tsv",
        "not one set",
    ),
    (
        tpm_column_does_not_sum,
        "tpm_column_sums",
        "viral_abundance/breadth_filtered/votu_tpm.tsv",
        "S1 sums to",
    ),
    (
        region_outside_its_parent,
        "region_coordinates",
        "viral_quality/S1/decisions.tsv",
        "not within its parent",
    ),
    (
        non_public_status_word,
        "status_records",
        "viral_quality/S1/status.json",
        "'done'",
    ),
    (
        older_word_in_a_summary_table,
        "summary_state_words",
        "result_summary/annotation.tsv",
        "provided for completed",
    ),
    (
        summary_sources_missing,
        "summary_abundance_set",
        "result_summary/sources.tsv",
        "missing",
    ),
]


@pytest.mark.parametrize(("breaks", "check", "file", "reason"), BREAKS, ids=[b[0].__name__ for b in BREAKS])
def test_each_broken_contract_fails_its_check_with_the_file_and_reason(
    tmp_path, capsys, breaks, check, file, reason
):
    fixture = finished_run(tmp_path)
    breaks(fixture)
    before = snapshot(fixture.run)
    assert verify.main(["--run", str(fixture.run)]) == 1
    assert snapshot(fixture.run) == before
    report = verify.build_report(fixture.run)
    assert failing(report) == {check}
    failures = results_by_check(report)[check]["failures"]
    assert any(item["file"].endswith(file) and reason in item["reason"] for item in failures), failures
    assert f"FAIL  {check}" in capsys.readouterr().out


def test_an_empty_catalog_and_an_imported_abundance_set_meet_the_contracts(tmp_path):
    empty = verify.build_report(finished_run(tmp_path / "empty", empty=True).run)
    assert failing(empty) == set() and empty["summary"]["not_applicable"] == 0
    assert "0 representatives" in results_by_check(empty)["representatives_unique"]["detail"]
    imported = verify.build_report(finished_run(tmp_path / "imported", imported=True).run)
    checks = results_by_check(imported)
    assert failing(imported) == set(), [checks[name] for name in failing(imported)]
    assert "abundance_origin imported, abundance_policy explicit" in checks["summary_abundance_set"]["detail"]
    assert "4 TPM matrices" in checks["tpm_column_sums"]["detail"]  # the imported one too


def test_a_run_without_the_modules_says_not_applicable(tmp_path, capsys):
    fixture = finished_run(tmp_path)
    for module in (
        "viral_abundance",
        "result_summary",
        "amg_evidence",
        "catalog_quality",
    ):
        shutil.rmtree(fixture.results / module)
    config = fixture.run / "provenance/attempts/a1/effective-config.json"
    effective = json.loads(config.read_text())
    effective["modules"] = {name: effective["modules"][name] for name in ("viral_quality", "viral_catalog")}
    config.write_text(json.dumps(effective))
    assert verify.main(["--run", str(fixture.run)]) == 0
    report = verify.build_report(fixture.run)
    states = {name: item["result"] for name, item in results_by_check(report).items()}
    assert {name for name, state in states.items() if state == "not_applicable"} == {
        "matrix_sample_columns",
        "amg_positive_samples",
        "summary_abundance_set",
        "summary_matrices_one_shape",
        "default_policy_copies",
        "tpm_column_sums",
        "summary_state_words",
    }
    assert {name for name, state in states.items() if state == "pass"} == {
        "representatives_unique",
        "votu_ids_known",
        "membership_rules",
        "region_coordinates",
        "member_samples",
        "status_records",
    }
    assert (
        "not applicable  summary_abundance_set: result_summary is not in this run" in capsys.readouterr().out
    )


def test_a_module_in_the_run_without_its_files_fails(tmp_path):
    fixture = finished_run(tmp_path)
    shutil.rmtree(fixture.results / "catalog_quality")
    report = verify.build_report(fixture.run)
    assert failing(report) == {"region_coordinates"}
    reasons = [item["reason"] for item in results_by_check(report)["region_coordinates"]["failures"]]
    assert reasons == ["missing (catalog_quality is in the run)"]


def test_a_run_whose_samples_table_is_gone_fails_the_sample_checks(tmp_path):
    """The samples come from the table the attempt recorded, under PROJECT/.workflow (a run copied
    without its project has none); its absence is named, not read as no samples."""
    fixture = finished_run(tmp_path)
    samples = fixture.project / ".workflow/configurations/c1/samples.tsv"
    samples.unlink()
    report = verify.build_report(fixture.run)
    assert failing(report) == {
        "matrix_sample_columns",
        "member_samples",
        "amg_positive_samples",
    }
    for name in failing(report):
        assert results_by_check(report)[name]["failures"] == [
            {
                "file": str(samples),
                "reason": f"the run's samples table is not readable: {samples}",
            }
        ]


def test_a_directory_that_is_not_a_run_is_refused(tmp_path):
    done = subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts/verify_contracts.py"),
            "--run",
            str(tmp_path),
        ],
        capture_output=True,
        text=True,
    )
    assert done.returncode == 2 and "ERROR [IDN001]" in done.stderr and "NEXT:" in done.stderr


@pytest.mark.parametrize("change", ["none", "same_size", "missing_receipt", "protected_path"])
def test_explicit_acceptance_requires_receipts_for_completed_results(tmp_path, change):
    from control.products import record_products

    fixture = finished_run(tmp_path)
    record_products(fixture, [fixture.results])
    path = fixture.results / "result_summary/annotation.tsv"
    registry = fixture.run / "provenance/products.json"
    receipt = json.loads(registry.read_text())
    target = path.relative_to(fixture.run).as_posix()
    if change == "same_size":
        content = path.read_bytes()
        path.write_bytes(content.replace(b"votu\tlength", b"votu\txength", 1))
        assert path.read_bytes() != content
        assert path.stat().st_size == receipt["files"][target]["size"]
    elif change == "missing_receipt":
        receipt["files"].pop(target)
        registry.write_text(json.dumps(receipt))
    elif change == "protected_path":
        receipt["files"]["results/../../outside.tsv"] = receipt["files"][target]
        registry.write_text(json.dumps(receipt))
    command = [
        sys.executable,
        str(ROOT / "scripts/verify_contracts.py"),
        "--run",
        str(fixture.run),
        "--require-product-receipts",
        "--json",
    ]
    result = subprocess.run(command, capture_output=True, text=True)
    assert result.returncode == (0 if change == "none" else 1), result.stdout + result.stderr
    checks = results_by_check(json.loads(result.stdout))
    assert checks["product_receipts"]["result"] == ("pass" if change == "none" else "fail")
