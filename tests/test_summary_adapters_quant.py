"""Contract and parity fixtures for the DRAM-v and abundance result adapters."""

import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "workflow/scripts"), str(ROOT / "workflow/scripts/tables")]
from lib.abundance_bundle import MATRIX_NAMES, external_abundance_markers  # noqa: E402
from summary.adapters_quant import read_abundance_bundle, read_dramv_table  # noqa: E402
from source_functions import read_dramv  # noqa: E402


def write_set(folder, body="vOTU\tS2\tS1\nv1\t0.000000\t2\nv2\t4\t0\n"):
    folder.mkdir(parents=True, exist_ok=True)
    paths = {}
    for metric, filename in MATRIX_NAMES.items():
        path = folder / filename
        path.write_text(body)
        paths[metric] = str(path)
    return paths


def marker(folder, **record):
    path = folder / "status.json"
    path.write_text(json.dumps(record))
    return path


def test_dramv_adapts_native_index_and_legacy_gene_positions(tmp_path):
    native = tmp_path / "annotations.tsv"
    native.write_text(
        "\tscaffold\tgene_position\tstart_position\tend_position\tamg_flags\tko_id\n"
        "v1_1\tv1\t1\t1\t90\tM\tK00001,K00002\n"
        "v1_2\tv1\t2\t80\t150\tMT\tK00002\n"
        "v2_1\tv2\t1\t1\t100\tF\t\n"
    )
    observed = read_dramv_table(native, {"v1", "v2"})
    assert observed == read_dramv(native)
    assert observed["v1"]["dramv_gene_count"] == 2
    assert observed["v1"]["dramv_ko_ids"] == "K00001;K00002"
    assert observed["v1"]["dramv_amg_gene_count"] == 1
    legacy = tmp_path / "legacy.tsv"
    legacy.write_text("scaffold\tgene_position\tko_id\n" "v1\t1.0\tK00001\n" "v1\t2\tK00002\n" "v2\t1\t\n")
    assert read_dramv_table(legacy, {"v1", "v2"}) == read_dramv(legacy)


@pytest.mark.parametrize(
    "contents, message",
    [
        ("other\tko_id\nv1\tK00001\n", "required columns"),
        ("scaffold\tscaffold\nv1\tv1\n", "duplicate column"),
        ("scaffold\tko_id\nv1\n", "expected 2 fields"),
        ("scaffold\tko_id\n\tK00001\n", "blank scaffold"),
        ("scaffold\tko_id\nv9\tK00001\n", "unknown scaffold"),
        ("\tscaffold\ng1\tv1\ng1\tv2\n", "duplicate ORF"),
        ("gene_id\tscaffold\n\tv1\n", "blank ORF"),
        ("scaffold\tgene_position\nv1\t1\nv1\t1.0\n", "duplicate gene position"),
        ("scaffold\tstart_position\tend_position\nv1\t90\t2\n", "invalid gene coordinates"),
        (
            "scaffold\tstart_position\tend_position\nv1\t1\t2\nv1\t1\t2\n",
            "duplicate gene coordinates",
        ),
    ],
)
def test_invalid_dramv_rejected_before_gene_aggregation(tmp_path, contents, message):
    path = tmp_path / "annotations.tsv"
    path.write_text(contents)
    with pytest.raises(ValueError, match=message):
        read_dramv_table(path, {"v1", "v2"})


def test_empty_dramv_and_missing_input_have_distinct_outcomes(tmp_path):
    empty = tmp_path / "empty.tsv"
    empty.write_text("\tscaffold\tamg_flags\n")
    assert read_dramv_table(empty, set()) == {}
    with pytest.raises(FileNotFoundError):
        read_dramv_table(tmp_path / "missing.tsv", set())


def test_native_abundance_bundle_keeps_sample_order_and_zero_strings(tmp_path):
    out = tmp_path / "run/results/result_summary"
    folder = out.parent / "viral_abundance/coverm_primary"
    paths = write_set(folder)
    status = marker(folder, state="succeeded", policy="coverm_primary", samples=["S2", "S1"])
    bundle = read_abundance_bundle(paths, {"v1", "v2"}, out, status_path=status)
    assert (bundle.origin, bundle.policy) == ("this_run", "primary")
    assert bundle.sample_ids == ["S2", "S1"]
    assert bundle.matrices["counts"]["v1"]["S2"] == "0.000000"
    assert bundle.paths["tpm"] == Path(paths["tpm"]).resolve()


@pytest.mark.parametrize(
    "body, message",
    [
        ("feature\tS2\tS1\nv1\t2\t1\nv2\t1\t4\n", "required columns"),
        ("vOTU\t\tS1\nv1\t0\t2\nv2\t4\t0\n", "blank sample"),
        ("vOTU\tS1\tS1\nv1\t0\t2\nv2\t4\t0\n", "duplicate column"),
        ("vOTU\tS2\tS1\nv1\t0\nv2\t4\t0\n", "expected 3 fields"),
        ("vOTU\tS2\tS1\nv1\t0\t2\nv1\t4\t0\n", "duplicate vOTU"),
        ("vOTU\tS2\tS1\nv1\t0\t2\nforeign\t4\t0\n", "matrix/catalog ID mismatch"),
        ("vOTU\tS2\tS1\nv1\tNaN\t2\nv2\t4\t0\n", "Invalid matrix value"),
        ("vOTU\tS2\tS1\nv1\tNA\t2\nv2\t4\t0\n", "Invalid matrix value"),
        ("vOTU\tS2\tS1\nv1\t-1\t2\nv2\t4\t0\n", "Invalid matrix value"),
        ("vOTU\tS1\tS2\nv1\t0\t2\nv2\t4\t0\n", "sample columns differ"),
    ],
)
def test_abundance_bundle_rejects_bad_axes_and_non_values(tmp_path, body, message):
    paths = write_set(tmp_path / "tables")
    Path(paths["rpkm"]).write_text(body)
    with pytest.raises(ValueError, match=message):
        read_abundance_bundle(paths, {"v1", "v2"}, tmp_path / "result_summary")


def test_abundance_bundle_distinguishes_empty_catalog_missing_matrix_and_real_zero(tmp_path):
    folder = tmp_path / "tables"
    paths = write_set(folder, "vOTU\tS1\n")
    out = tmp_path / "result_summary"
    bundle = read_abundance_bundle(paths, set(), out)
    assert (bundle.origin, bundle.policy, bundle.identity) == ("imported", "explicit", "unverified")
    assert all(matrix == {} for matrix in bundle.matrices.values())
    tpm = paths.pop("tpm")
    with pytest.raises(ValueError, match="tpm"):
        read_abundance_bundle(paths, set(), out)
    paths["tpm"] = tpm
    Path(tpm).unlink()
    with pytest.raises(FileNotFoundError):
        read_abundance_bundle(paths, set(), out)


def test_external_known_markers_must_be_declared_and_consistent(tmp_path):
    primary = tmp_path / "primary"
    strict = tmp_path / "strict"
    paths = write_set(primary)
    paths["rpkm"] = write_set(strict)["rpkm"]
    marker(primary, policy="coverm_primary")
    marker(strict, default_policy="strict")
    out = tmp_path / "result_summary"
    discovered = external_abundance_markers(paths)
    assert discovered == {
        str(primary.resolve()): str((primary / "status.json").resolve()),
        str(strict.resolve()): str((strict / "status.json").resolve()),
    }
    with pytest.raises(ValueError, match="conflicting policies"):
        read_abundance_bundle(paths, {"v1", "v2"}, out, external_status_paths=discovered)
    assert read_abundance_bundle(paths, {"v1", "v2"}, out).identity == "unverified"


def test_native_abundance_refuses_mixed_folders_and_unrelated_status(tmp_path):
    out = tmp_path / "run/results/result_summary"
    root = out.parent / "viral_abundance"
    source = root / "coverm_primary"
    different = root / "coverm_strict"
    paths = write_set(source)
    wrong = write_set(different)
    status = marker(different, state="completed", policy="strict")
    with pytest.raises(ValueError, match="status.*selected"):
        read_abundance_bundle(paths, {"v1", "v2"}, out, status_path=status)
    paths["tpm"] = wrong["tpm"]
    with pytest.raises(ValueError, match="not one set"):
        read_abundance_bundle(paths, {"v1", "v2"}, out)


def test_native_bundle_requires_declared_status_and_consistent_producer_inventory(tmp_path):
    out = tmp_path / "run/results/result_summary"
    folder = out.parent / "viral_abundance/coverm_primary"
    paths = write_set(folder)
    status = marker(folder, state="succeeded", policy="coverm_primary", samples=["S1", "S2"])
    with pytest.raises(ValueError, match="requires the selected policy status"):
        read_abundance_bundle(paths, {"v1", "v2"}, out)
    with pytest.raises(ValueError, match="status sample columns differ"):
        read_abundance_bundle(paths, {"v1", "v2"}, out, status_path=status)
    marker(folder, state="succeeded", policy="coverm_strict")
    with pytest.raises(ValueError, match="policy does not match"):
        read_abundance_bundle(paths, {"v1", "v2"}, out, status_path=status)
    marker(folder, state="no_candidates", policy="coverm_primary", reference_sequences=0)
    with pytest.raises(ValueError, match="reference count differs"):
        read_abundance_bundle(paths, {"v1", "v2"}, out, status_path=status)


def completed_abundance(run, identity):
    from types import SimpleNamespace

    from control.products import record_products

    paths = write_set(run / "results/viral_abundance/coverm_primary")
    provenance = run / "provenance"
    provenance.mkdir()
    (provenance / "run.json").write_text(json.dumps({"identity": identity}))
    record_products(SimpleNamespace(run=run), paths.values())
    return paths


def test_control_rejects_distinct_known_import_owners_but_accepts_relocation(tmp_path):
    from shutil import copytree

    from lib.abundance_bundle import check_external_abundance_origins

    left, right, moved = (tmp_path / n for n in ("left", "right", "moved"))
    first = completed_abundance(left, "a" * 64)
    second = completed_abundance(right, "b" * 64)
    copytree(left, moved)
    tpm_copy = moved / Path(first["tpm"]).relative_to(left)
    check_external_abundance_origins({**first, "tpm": tpm_copy})
    with pytest.raises(ValueError, match="conflicting receipted run identities"):
        check_external_abundance_origins({**first, "tpm": second["tpm"]})


def test_control_refuses_tampered_receipt_payload_and_accepts_legacy(tmp_path):
    from control.identity import IdentityError
    from lib.abundance_bundle import check_external_abundance_origins

    completed = completed_abundance(tmp_path / "known", "a" * 64)
    tpm = Path(completed["tpm"])
    tpm.write_text(tpm.read_text().replace("\t2\n", "\t3\n"))
    with pytest.raises(IdentityError, match="changed"):
        check_external_abundance_origins(completed)
    run = tmp_path / "legacy"
    legacy = write_set(run / "results/viral_abundance")
    (run / "provenance").mkdir()
    (run / "provenance/run.json").write_text(json.dumps({"identity": "b" * 64}))
    check_external_abundance_origins(legacy)


def test_equal_run_id_does_not_equate_different_completed_policy_bundles(tmp_path):
    from types import SimpleNamespace

    from control.products import record_products
    from lib.abundance_bundle import check_external_abundance_origins

    left, right = tmp_path / "first", tmp_path / "repeated"
    first = completed_abundance(left, "a" * 64)
    second = completed_abundance(right, "a" * 64)
    matrix = Path(second["rpkm"])
    matrix.write_text(matrix.read_text().replace("\t2\n", "\t3\n"))
    record_products(SimpleNamespace(run=right), second.values())
    with pytest.raises(ValueError, match="conflicting receipted bundle hashes"):
        check_external_abundance_origins({**first, "tpm": second["tpm"]})


def test_typed_bundle_rejects_declared_failed_external_policy(tmp_path):
    folder = tmp_path / "tables"
    paths = write_set(folder)
    status = marker(folder, state="failed", policy="coverm_primary")
    with pytest.raises(ValueError, match="no usable abundance result.*failed"):
        read_abundance_bundle(
            paths,
            {"v1", "v2"},
            tmp_path / "result_summary",
            external_status_paths={str(folder.resolve()): str(status)},
        )
