"""`pipeline.py compare`: what each statistic is computed from (audit V35, V43, V55; decision B5-D6).

* V35: the report names each run's diversity table, the matrix and policy that table was computed from
  (its own `status.json`), the samples the two runs share, and that the statistics use all samples of
  each run. With no shared sample the vOTU statistics are `NA` with a reason, not an overlap of 1.
* V43: a missing table is an error with a code and a NEXT step, not an empty catalog; a header-only
  matrix (a real empty catalog) is zero vOTUs over the samples its header names.
* V55: vOTUs are matched by the SHA-256 of their representative sequence, read from the catalog FASTA
  each run's matrices are rows of (its own `representatives.fna`, or the imported `inputs.viral_catalog`),
  never by vOTU name: self-built against self-built, import against import, self-built against import.

Every run here is a fixture of a finished run (recorded configuration, catalog, CoverM matrices);
`alpha.tsv` and its `status.json` are written by the module's own script.
"""

import csv
import gzip
import hashlib
import json
import math
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
sys.path.insert(0, str(ROOT / "scripts"))
import pipeline  # noqa: E402
from control.products import record_products  # noqa: E402

DIVERSITY = ROOT / "workflow/scripts/diversity/compute.py"
POLICIES = {"default_policy": "primary", "coverm_policies": ["primary", "strict"]}
SEQUENCES = {"v1": "ACGTACGTAAAA", "v2": "GGGGCCCCTTTT", "v3": "ATATATATCCCC"}
# Mean TPM 50, 20, 5 in both runs unless a test says otherwise.
PRIMARY = {"v1": [60, 40], "v2": [30, 10], "v3": [5, 5]}
STRICT = {"v1": [30, 0], "v2": [10, 10], "v3": [0, 10]}


def write_matrix(path, samples, matrix):
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = ["\t".join(["vOTU", *samples])]
    lines += ["\t".join([votu, *map(str, values)]) for votu, values in matrix.items()]
    path.write_text("\n".join(lines) + "\n")


def write_fasta(path, sequences, compress=False):
    path.parent.mkdir(parents=True, exist_ok=True)
    text = "".join(f">{name} description\n{sequence}\n" for name, sequence in sequences.items())
    path.write_bytes(gzip.compress(text.encode()) if compress else text.encode())
    return path


def make_run(
    root,
    samples=("S1", "S2"),
    sequences=None,
    primary=None,
    strict=None,
    imported=None,
    diversity="primary",
):
    """A finished run. ``imported`` is an external catalog FASTA (inputs.viral_catalog), else the run built
    its own catalog from ``sequences``; ``diversity`` is the policy viral_diversity read (None: disabled)."""
    run = root / "run"
    sequences = SEQUENCES if sequences is None else sequences
    primary = PRIMARY if primary is None else primary
    strict = STRICT if strict is None else strict
    samples = list(samples)
    modules = {
        "viral_abundance": {"enabled": True, "parameters": POLICIES},
        "viral_catalog": {"enabled": imported is None, "parameters": {}},
        "viral_diversity": {"enabled": diversity is not None, "parameters": {"policy": diversity}},
    }
    inputs = {}
    identity = {}
    if imported is None:
        write_fasta(run / "results/viral_catalog/representatives.fna", sequences)
        members = ["joint_id\tsample_id\tsequence_sha256"]
        members += [
            f"{name}\tS1\t{hashlib.sha256(sequence.upper().encode()).hexdigest()}"
            for name, sequence in sequences.items()
        ]
        (run / "results/viral_catalog/members.tsv").write_text("\n".join(members) + "\n")
    else:
        inputs["viral_catalog"] = str(imported)
        content = hashlib.sha256(Path(imported).read_bytes()).hexdigest()
        identity["input_roles"] = {"viral_catalog": {"content_identity": content}}
    attempt = run / "provenance/attempts/a1"
    attempt.mkdir(parents=True)
    (attempt / "record.json").write_text(json.dumps({"attempt": "a1", "state": "succeeded", "started": "t"}))
    (attempt / "effective-config.json").write_text(json.dumps({"inputs": inputs, "modules": modules}))
    (run / "provenance/run.json").write_text(
        json.dumps({"identity": "f" * 64, "scientific_identity": identity})
    )
    abundance = run / "results/viral_abundance"
    write_matrix(abundance / "coverm_primary/votu_tpm.tsv", samples, primary)
    write_matrix(abundance / "coverm_strict/votu_tpm.tsv", samples, strict)
    retained = [sum(1 for values in primary.values() if values[index] > 0) for index in range(len(samples))]
    summary = ["sample_id\tbreadth_retained_votu\tpolicy"]
    summary += [f"{sample}\t{count}\tprimary" for sample, count in zip(samples, retained)]
    (abundance / "coverm_primary/sample_mapping_summary.tsv").write_text("\n".join(summary) + "\n")
    if diversity is not None:
        matrix = abundance / f"coverm_{diversity}/votu_tpm.tsv"
        command = [sys.executable, str(DIVERSITY), "--abundance", str(matrix), "--policy", diversity]
        command += ["--pcoa-axes", "2", "--outdir", str(run / "results/viral_diversity")]
        command += [
            "--accumulation-permutations",
            "5",
            "--accumulation-seed",
            "1",
            "--core-thresholds",
            "0.5",
        ]
        result = subprocess.run(command, capture_output=True, text=True)
        assert result.returncode == 0, result.stderr
    return run


def compare(tmp_path, a, b, capsys, *, sample_scope="all"):
    """Run `pipeline.py compare`; (exit code, compare.json or None, compare.md text, stderr)."""
    out = tmp_path / "compared"
    code = pipeline.main(
        ["compare", "--run", str(a), "--run", str(b), "--output", str(out), "--samples", sample_scope]
    )
    err = capsys.readouterr().err
    report = out / "compare.json"
    data = json.loads(report.read_text()) if report.is_file() else None
    text = (out / "compare.md").read_text() if (out / "compare.md").is_file() else ""
    return code, data, text, err


def shannon(values):
    total = sum(values)
    return -sum(v / total * math.log(v / total) for v in values if v > 0)


# ---------------------------------------------------------------- V35: diversity source and samples


def test_each_diversity_table_is_reported_with_its_own_policy_and_matrix(tmp_path, capsys):
    a = make_run(tmp_path / "a", diversity="strict")
    b = make_run(tmp_path / "b", diversity="primary")
    code, data, text, err = compare(tmp_path, a, b, capsys)
    assert code == 0, err
    assert data["abundance_policy"] == ["primary", "primary"]
    assert data["native_product_receipts"] == ["unverified", "unverified"]
    first, second = data["diversity"]
    assert (first["policy"], first["abundance"]) == (
        "strict",
        "results/viral_abundance/coverm_strict/votu_tpm.tsv",
    )
    assert (second["policy"], second["abundance"]) == (
        "primary",
        "results/viral_abundance/coverm_primary/votu_tpm.tsv",
    )
    assert first["table"] == "results/viral_diversity/alpha.tsv"
    # Mean Shannon of A is the strict table's: S1 (30, 10), S2 (10, 10).
    strict_mean = round((shannon([30, 10]) + shannon([10, 10])) / 2, 4)
    primary_mean = round((shannon([60, 30, 5]) + shannon([40, 10, 5])) / 2, 4)
    assert data["mean_shannon"] == [strict_mean, primary_mean]
    assert "policy strict" in text and "results/viral_abundance/coverm_strict/votu_tpm.tsv" in text
    assert data["sample_sets"]["shared"] == 2 and data["sample_sets"]["statistics_use"]
    assert "Samples in both runs | 2 |" in text


def test_compare_follows_product_paths_in_the_recorded_release(tmp_path, capsys):
    a, b = (make_run(tmp_path / name) for name in ("a", "b"))
    release = tmp_path / "release"
    catalog = release / "modules/viral_catalog"
    abundance = release / "modules/viral_abundance"
    diversity = release / "modules/viral_diversity"
    catalog.mkdir(parents=True)
    abundance.mkdir()
    diversity.mkdir()

    route = json.loads((ROOT / "modules/viral_catalog/legacy-routing.json").read_text())
    new_catalog = "results/viral_catalog/products/catalog.fna"
    route["product"]["relative_file"] = new_catalog
    (catalog / "legacy-routing.json").write_text(json.dumps(route))
    products = yaml.safe_load((ROOT / "modules/viral_abundance/module.yaml").read_text())
    products["provides"]["primary"]["files"]["tpm"] = "products/primary/tpm.tsv"
    products["legacy_comparison_summary"] = "sample-summary.tsv"
    (abundance / "module.yaml").write_text(yaml.safe_dump(products))
    (diversity / "module.yaml").write_text(
        "name: viral_diversity\n"
        "legacy_comparison_inputs:\n"
        "  diversity:\n"
        "    order: 1\n"
        "    files: {table: products/alpha.tsv, status: products/metrics.json}\n"
    )
    for before, after in (
        ("results/viral_catalog/representatives.fna", new_catalog),
        (
            "results/viral_abundance/coverm_primary/votu_tpm.tsv",
            "results/viral_abundance/products/primary/tpm.tsv",
        ),
        (
            "results/viral_abundance/coverm_primary/sample_mapping_summary.tsv",
            "results/viral_abundance/products/primary/sample-summary.tsv",
        ),
        ("results/viral_diversity/alpha.tsv", "results/viral_diversity/products/alpha.tsv"),
        ("results/viral_diversity/status.json", "results/viral_diversity/products/metrics.json"),
    ):
        (a / after).parent.mkdir(parents=True, exist_ok=True)
        (a / before).rename(a / after)
    attempt_path = a / "provenance/attempts/a1/record.json"
    attempt = json.loads(attempt_path.read_text())
    attempt_path.write_text(json.dumps({**attempt, "release": str(release)}))

    code, data, _, err = compare(tmp_path, a, b, capsys, sample_scope="shared")

    assert code == 0, err
    assert data["catalog"] == [new_catalog, "results/viral_catalog/representatives.fna"]
    assert data["diversity"][0]["table"] == "results/viral_diversity/products/alpha.tsv"
    assert data["mean_shannon"][0] == data["mean_shannon"][1]


def test_no_shared_sample_gives_no_votu_overlap_or_correlation(tmp_path, capsys):
    a = make_run(tmp_path / "a")
    b = make_run(tmp_path / "b", samples=("T1", "T2"))
    code, data, text, err = compare(tmp_path, a, b, capsys)
    assert code == 0, err
    assert data["sample_sets"] == {
        "a": 2,
        "b": 2,
        "shared": 0,
        "only_in_a": ["S1", "S2"],
        "only_in_b": ["T1", "T2"],
        "statistics_use": data["sample_sets"]["statistics_use"],
    }
    assert data["top_overlap_jaccard"] is None and data["mean_tpm_spearman_shared"] is None
    assert data["not_computed"] == {
        "top_overlap_jaccard": "no_shared_samples",
        "mean_tpm_spearman_shared": "no_shared_samples",
    }
    assert "| Overlap of the 10 most abundant (Jaccard) | NA (no_shared_samples) |" in text
    # Per-run values stay: they describe each run alone.
    assert data["votus"] == [3, 3] and data["mean_shannon"][0] is not None


def test_partly_shared_samples_are_counted_and_statistics_use_every_sample(tmp_path, capsys):
    a = make_run(tmp_path / "a")
    b = make_run(tmp_path / "b", samples=("S2", "S3"), primary={"v1": [40, 60], "v2": [10, 30], "v3": [5, 5]})
    code, data, _, err = compare(tmp_path, a, b, capsys)
    assert code == 0, err
    sets = data["sample_sets"]
    assert (sets["shared"], sets["only_in_a"], sets["only_in_b"]) == (1, ["S1"], ["S3"])
    assert "all samples of each run" in sets["statistics_use"]
    assert data["samples"]["mean_tpm"] == [2, 2]
    assert data["top_overlap_jaccard"] == 1.0 and data["mean_tpm_spearman_shared"] == 1.0


# ---------------------------------------------------------------- V43: missing tables, empty catalogs


@pytest.mark.parametrize(
    "relative",
    [
        "results/viral_abundance/coverm_primary/votu_tpm.tsv",
        "results/viral_abundance/coverm_primary/sample_mapping_summary.tsv",
        "results/viral_diversity/alpha.tsv",
        "results/viral_diversity/status.json",
        "results/viral_catalog/representatives.fna",
    ],
    ids=["tpm", "summary", "alpha", "diversity_status", "catalog"],
)
def test_a_missing_table_is_a_coded_error_not_an_empty_result(tmp_path, capsys, relative):
    a = make_run(tmp_path / "a")
    b = make_run(tmp_path / "b")
    (b / relative).unlink()
    code, data, _, err = compare(tmp_path, a, b, capsys)
    assert code == 2 and data is None
    assert "ERROR [SEN004]" in err and relative in err and "NEXT:" in err


def test_a_header_only_matrix_is_an_empty_catalog_with_its_samples(tmp_path, capsys):
    a = make_run(tmp_path / "a")
    b = make_run(tmp_path / "b", sequences={}, primary={}, strict={}, diversity=None)
    assert (b / "results/viral_abundance/coverm_primary/votu_tpm.tsv").read_text() == "vOTU\tS1\tS2\n"
    code, data, text, err = compare(tmp_path, a, b, capsys)
    assert code == 0, err
    assert data["votus"] == [3, 0] and data["shared_votus"] == 0
    assert data["samples"]["mean_tpm"] == [2, 2]
    assert data["retained_votu_by_sample"][1] == {"S1": 0, "S2": 0}
    # One top set empty, the other not: Jaccard is defined (0); no shared vOTU to correlate.
    assert data["top_overlap_jaccard"] == 0.0
    assert data["not_computed"] == {"mean_tpm_spearman_shared": "fewer_than_3_shared_votus"}
    assert data["mean_shannon"][1] is None
    assert data["diversity"][1]["mean_shannon_reason"] == "viral_diversity_not_enabled"
    assert "NA (viral_diversity_not_enabled)" in text


def test_two_empty_catalogs_have_no_jaccard(tmp_path, capsys):
    a = make_run(tmp_path / "a", sequences={}, primary={}, strict={}, diversity=None)
    b = make_run(tmp_path / "b", sequences={}, primary={}, strict={}, diversity=None)
    code, data, _, err = compare(tmp_path, a, b, capsys)
    assert code == 0, err
    assert data["votus"] == [0, 0] and data["top_overlap_jaccard"] is None
    assert data["not_computed"]["top_overlap_jaccard"] == "both_sets_empty"


# ---------------------------------------------------------------- V55: identity from sequences


def test_imported_catalogs_that_reuse_names_share_no_votu(tmp_path, capsys):
    other = {"v1": "TTTTTTTTGGGG", "v2": "CCCCAAAAGGGG", "v3": "GAGAGAGATTTT"}
    a = make_run(tmp_path / "a", imported=write_fasta(tmp_path / "imports/a.fna", SEQUENCES))
    b = make_run(tmp_path / "b", imported=write_fasta(tmp_path / "imports/b.fna", other))
    code, data, _, err = compare(tmp_path, a, b, capsys)
    assert code == 0, err
    assert data["shared_votus"] == 0 and data["top_overlap_jaccard"] == 0.0
    assert data["mean_tpm_spearman_shared"] is None
    assert data["not_computed"] == {"mean_tpm_spearman_shared": "fewer_than_3_shared_votus"}
    assert data["catalog"] == [str(tmp_path / "imports/a.fna"), str(tmp_path / "imports/b.fna")]


def test_a_self_built_catalog_and_an_import_of_its_fasta_share_every_votu(tmp_path, capsys):
    joint = {
        f"S1__{name}__{hashlib.sha256(seq.encode()).hexdigest()[:16]}": seq for name, seq in SEQUENCES.items()
    }
    tpm = dict(zip(joint, PRIMARY.values()))
    a = make_run(tmp_path / "a", sequences=joint, primary=tpm, strict=dict(zip(joint, STRICT.values())))
    # The import is the same representatives, lower-case and gzip-compressed (init --catalog accepts both).
    lower = {name: sequence.lower() for name, sequence in joint.items()}
    imported = write_fasta(tmp_path / "imports/catalog.fna.gz", lower, compress=True)
    b = make_run(tmp_path / "b", imported=imported, primary=tpm, strict=dict(zip(joint, STRICT.values())))
    code, data, _, err = compare(tmp_path, a, b, capsys)
    assert code == 0, err
    assert data["shared_votus"] == 3 and data["top_overlap_jaccard"] == 1.0
    assert data["mean_tpm_spearman_shared"] == 1.0 and data["not_computed"] == {}
    assert data["catalog"][0] == "results/viral_catalog/representatives.fna"


def test_self_built_catalogs_match_by_sequence_whatever_their_names(tmp_path, capsys):
    renamed = {f"X_{name}": sequence for name, sequence in SEQUENCES.items()}
    a = make_run(tmp_path / "a")
    b = make_run(
        tmp_path / "b",
        sequences=renamed,
        primary={f"X_{name}": values for name, values in PRIMARY.items()},
        strict={f"X_{name}": values for name, values in STRICT.items()},
    )
    code, data, _, err = compare(tmp_path, a, b, capsys)
    assert code == 0, err
    assert data["shared_votus"] == 3 and data["top_overlap_jaccard"] == 1.0
    assert data["mean_tpm_spearman_shared"] == 1.0


def test_an_import_changed_since_the_run_is_refused(tmp_path, capsys):
    imported = write_fasta(tmp_path / "imports/a.fna", SEQUENCES)
    a = make_run(tmp_path / "a", imported=imported)
    b = make_run(tmp_path / "b")
    write_fasta(imported, {**SEQUENCES, "v3": "ATATATATCCCG"})
    code, data, _, err = compare(tmp_path, a, b, capsys)
    assert code == 2 and data is None
    assert "ERROR [SEN005]" in err and "changed" in err and "NEXT:" in err


def test_a_matrix_row_without_a_representative_sequence_is_refused(tmp_path, capsys):
    a = make_run(tmp_path / "a", sequences={"v1": SEQUENCES["v1"], "v2": SEQUENCES["v2"]})
    b = make_run(tmp_path / "b")
    code, data, _, err = compare(tmp_path, a, b, capsys)
    assert code == 2 and data is None
    assert "ERROR [SEN005]" in err and "v3" in err


def test_two_representatives_with_one_sequence_are_refused(tmp_path, capsys):
    a = make_run(tmp_path / "a", sequences={**SEQUENCES, "v3": SEQUENCES["v1"]})
    b = make_run(tmp_path / "b")
    code, data, _, err = compare(tmp_path, a, b, capsys)
    assert code == 2 and data is None
    assert "ERROR [SEN005]" in err and "v1" in err and "v3" in err


def test_retained_counts_come_from_the_runs_summary(tmp_path, capsys):
    a = make_run(tmp_path / "a")
    b = make_run(tmp_path / "b")
    code, data, _, err = compare(tmp_path, a, b, capsys)
    assert code == 0, err
    with (a / "results/viral_abundance/coverm_primary/sample_mapping_summary.tsv").open() as handle:
        rows = {
            row["sample_id"]: int(row["breadth_retained_votu"])
            for row in csv.DictReader(handle, delimiter="\t")
        }
    assert data["retained_votu_by_sample"] == [rows, rows] == [{"S1": 3, "S2": 3}] * 2


PRIMARY_TPM = "results/viral_abundance/coverm_primary/votu_tpm.tsv"
PRIMARY_SUMMARY = "results/viral_abundance/coverm_primary/sample_mapping_summary.tsv"
REPRESENTATIVES = "results/viral_catalog/representatives.fna"


@pytest.mark.parametrize(
    "operation,marker",
    [
        ("missing_v3", "v3"),
        ("header_only", "v1"),
        ("duplicate_v1", "v1"),
        ("duplicate_sample", "S1"),
        ("short_row", "line 2"),
        ("summary_samples", "S3"),
        ("summary_duplicate", "S1"),
    ],
)
def test_compare_refuses_invalid_tpm_and_summary_axes(tmp_path, capsys, operation, marker):
    a = make_run(tmp_path / "a", diversity=None)
    b = make_run(tmp_path / "b", diversity=None)
    tpm = b / PRIMARY_TPM
    lines = tpm.read_text().splitlines(keepends=True)
    replacements = {
        "missing_v3": lines[:-1],
        "header_only": lines[:1],
        "duplicate_v1": [*lines, "v1\t1\t1\n"],
        "duplicate_sample": ["vOTU\tS1\tS1\n", *lines[1:]],
        "short_row": [lines[0], "v1\t60\n", *lines[2:]],
    }
    if operation in replacements:
        tpm.write_text("".join(replacements[operation]))
    else:
        summary = b / PRIMARY_SUMMARY
        summary.write_text(
            summary.read_text().replace("S2", "S3" if operation == "summary_samples" else "S1")
        )
    code, data, text, err = compare(tmp_path, a, b, capsys)
    assert code == 2 and data is None and not text
    assert marker in err and ("ERROR [SEN002]" in err or "ERROR [SEN005]" in err)


@pytest.mark.parametrize(
    "relative,old,new",
    [
        (REPRESENTATIVES, "ACGTACGTAAAA", "TCGTACGTAAAA"),
        (PRIMARY_TPM, "v1\t60\t40", "v1\t00\t00"),
        (PRIMARY_SUMMARY, "S1\t3", "S1\t2"),
    ],
    ids=["representatives", "tpm", "sample_summary"],
)
def test_compare_rejects_same_size_changes_to_receipted_products(tmp_path, capsys, relative, old, new):
    a = make_run(tmp_path / "a", diversity=None)
    b = make_run(tmp_path / "b", diversity=None)
    for run in (a, b):
        record_products(
            SimpleNamespace(run=run), [run / name for name in (REPRESENTATIVES, PRIMARY_TPM, PRIMARY_SUMMARY)]
        )
    code, data, text, err = compare(tmp_path / "pristine", a, b, capsys)
    assert code == 0, err
    assert data["top_overlap_jaccard"] == data["mean_tpm_spearman_shared"] == 1.0
    changed = b / relative
    before = changed.read_text()
    changed.write_text(before.replace(old, new, 1))
    assert changed.read_text() != before
    assert changed.stat().st_size == len(before.encode())
    assert data["native_product_receipts"] == ["verified", "verified"]
    code, data, text, err = compare(tmp_path / "edited", a, b, capsys)
    assert code == 2 and data is None and not text
    assert "ERROR [IDN010]" in err and relative in err


def test_empty_historical_breadth_summary_with_no_sample_rows_is_valid(tmp_path, capsys):
    a = make_run(tmp_path / "a", diversity=None)
    b = make_run(tmp_path / "b", sequences={}, primary={}, strict={}, diversity=None)
    record = b / "provenance/attempts/a1/effective-config.json"
    effective = json.loads(record.read_text())
    effective["modules"]["viral_abundance"]["parameters"]["default_policy"] = "breadth_filtered"
    record.write_text(json.dumps(effective))
    folder = b / "results/viral_abundance"
    (folder / "votu_tpm.tsv").write_text("vOTU\tS1\tS2\n")
    (folder / "sample_mapping_summary.tsv").write_text("sample_id\tretained_votu\n")
    code, data, _, err = compare(tmp_path, a, b, capsys)
    assert code == 0, err
    assert data["votus"] == [3, 0] and data["samples"]["retained_votu"] == [2, 0]
