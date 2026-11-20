"""MAG integration with no representative MAG: a state, not a crash (audit V40).

When QC keeps no MAG, ``mag_catalog`` and ``mag_abundance`` legally write a header-only taxonomy and, per
sample, a header-only CoverM table (``mag/operations.py``: ``no_qualifying_genomes``). ``matrix`` and
``hosts`` of ``integrate_mag_virome.py`` run here as the rules call them. Zero representatives finish as
``empty_candidates`` in the matrix and joint-table provenance and in ``deliverables.tsv``, with header-only
tables. A missing abundance file, a sample that is not in the metadata, a MAG the taxonomy does not list and a
representative without a CoverM row are still errors. One representative is the positive control.
"""

import csv
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "workflow/scripts/integration/integrate_mag_virome.py"
COVERM_HEADER = "Genome\tRelative Abundance (%)\tMean\tCovered Fraction\n"


def run(*args):
    return subprocess.run([sys.executable, str(SCRIPT), *map(str, args)], capture_output=True, text=True)


def read(path):
    with Path(path).open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def header(path):
    return Path(path).read_text().splitlines()[0].split("\t")


def project(tmp_path, mags, samples=("s1", "s2")):
    """Inputs of the matrix and join steps; ``mags`` are the representatives (none: the zero case)."""
    (tmp_path / "metadata.tsv").write_text("sample_id\n" + "".join(f"{s}\n" for s in samples))
    (tmp_path / "taxonomy.tsv").write_text(
        "mag_id\ttaxonomy\trelease\n" + "".join(f"{m}\td__Bacteria;g__{m}\tr1\n" for m in mags)
    )
    paths = []
    for sample in samples:
        directory = tmp_path / "abundance" / sample
        directory.mkdir(parents=True)
        body = "".join(f"{m}\t5.0\t1.0\t0.9\n" for m in mags)
        (directory / "abundance.tsv").write_text(COVERM_HEADER + body)
        paths.append(directory / "abundance.tsv")
    (tmp_path / "virus.tsv").write_text(
        "sample_id\tvotu\ttpm\n" + "".join(f"{s}\tv1\t{3 if s == 's1' else 0}\n" for s in samples)
    )
    (tmp_path / "host.tsv").write_text(
        "virus_id\tdatabase_mode\tnative_prediction\n"
        'v1\tcustom_MAG_genome\t{"Host genome": "g1.fa"}\n'
        'v1\tGTDB_genus\t{"Host genus": "g__X"}\n'
    )
    (tmp_path / "function.tsv").write_text("mag_id\tdatabase\tannotation\tannotation_type\n")
    return paths


def matrix(tmp_path, paths):
    return run(
        "matrix",
        "--metadata",
        tmp_path / "metadata.tsv",
        "--taxonomy",
        tmp_path / "taxonomy.tsv",
        "--abundance",
        *paths,
        "--output",
        tmp_path / "out/mag_matrix.tsv",
        "--provenance",
        tmp_path / "out/matrix.provenance.json",
    )


def hosts(tmp_path):
    return run(
        "hosts",
        "--evidence",
        tmp_path / "host.tsv",
        "--mag-abundance",
        tmp_path / "out/mag_matrix.tsv",
        "--virus-abundance",
        tmp_path / "virus.tsv",
        "--taxonomy",
        tmp_path / "taxonomy.tsv",
        "--function",
        tmp_path / "function.tsv",
        "--output",
        tmp_path / "out",
        "--provenance",
        tmp_path / "out/join.provenance.json",
        "--status",
        tmp_path / "out/status.json",
    )


def provenance_status(tmp_path, name):
    return json.loads((tmp_path / "out" / name).read_text())["status"]


def test_zero_representatives_propagate_as_a_state_from_the_matrix_to_the_joint_table(tmp_path):
    paths = project(tmp_path, mags=[])
    result = matrix(tmp_path, paths)
    assert result.returncode == 0, result.stderr
    assert header(tmp_path / "out/mag_matrix.tsv") == ["feature_id", "s1", "s2"]
    assert read(tmp_path / "out/mag_matrix.tsv") == []
    assert header(tmp_path / "out/unmapped.tsv") == ["sample_id", "unmapped_percent"]
    assert read(tmp_path / "out/unmapped.tsv") == []
    assert provenance_status(tmp_path, "matrix.provenance.json") == "empty_candidates"

    result = hosts(tmp_path)
    assert result.returncode == 0, result.stderr
    assert provenance_status(tmp_path, "join.provenance.json") == "empty_candidates"
    state = json.loads((tmp_path / "out/status.json").read_text())
    assert state["state"] == "empty_candidates" and state["rows"]["virus_mag_edges.tsv"] == 0
    assert read(tmp_path / "out/virus_mag_by_sample.tsv") == []
    assert read(tmp_path / "out/virus_mag_edges.tsv") == []
    assert read(tmp_path / "out/mag_function_evidence.tsv") == []
    assert header(tmp_path / "out/virus_mag_by_sample.tsv")[:3] == ["virus_id", "mag_id", "sample_id"]
    # Both iPHoP calls are kept, as calls that name no project MAG.
    assert len(read(tmp_path / "out/host_predictions_not_MAG_specific.tsv")) == 2
    delivered = {row["table"]: row for row in read(tmp_path / "out/deliverables.tsv")}
    assert {t: r["status"] for t, r in delivered.items()} == {
        "virus_mag_edges.tsv": "empty_candidates",
        "virus_mag_by_sample.tsv": "empty_candidates",
        "host_predictions_not_MAG_specific.tsv": "computed",
        "mag_function_evidence.tsv": "empty_candidates",
    }
    assert delivered["host_predictions_not_MAG_specific.tsv"]["rows"] == "2"


def test_one_representative_is_computed_as_before(tmp_path):
    paths = project(tmp_path, mags=["g1"])
    assert matrix(tmp_path, paths).returncode == 0
    assert [(r["feature_id"], r["s1"], r["s2"]) for r in read(tmp_path / "out/mag_matrix.tsv")] == [
        ("g1", "5.0", "5.0")
    ]
    assert provenance_status(tmp_path, "matrix.provenance.json") == "computed"
    result = hosts(tmp_path)
    assert result.returncode == 0, result.stderr
    assert provenance_status(tmp_path, "join.provenance.json") == "computed"
    state = json.loads((tmp_path / "out/status.json").read_text())
    assert state["state"] == "completed" and state["rows"]["virus_mag_edges.tsv"] == 1
    assert len(read(tmp_path / "out/virus_mag_by_sample.tsv")) == 2
    assert [r["status"] for r in read(tmp_path / "out/deliverables.tsv")] == ["computed"] * 4
    assert {r["sample_detection"] for r in read(tmp_path / "out/virus_mag_by_sample.tsv")} == {
        "both_detected",
        "mag_only",
    }


def test_representatives_but_no_project_edges_are_no_hits(tmp_path):
    paths = project(tmp_path, mags=["other_mag"])
    assert matrix(tmp_path, paths).returncode == 0
    result = hosts(tmp_path)
    assert result.returncode == 0, result.stderr
    state = json.loads((tmp_path / "out/status.json").read_text())
    assert state["state"] == "no_hits" and state["rows"]["virus_mag_edges.tsv"] == 0


def test_a_missing_abundance_file_or_a_sample_mismatch_still_fails_with_no_representative(tmp_path):
    paths = project(tmp_path, mags=[])
    result = matrix(tmp_path, paths[:1])  # one file for two samples
    assert result.returncode != 0 and "one abundance file per metadata sample" in result.stderr
    stray = tmp_path / "abundance/s9"
    stray.mkdir()
    (stray / "abundance.tsv").write_text(COVERM_HEADER)
    result = matrix(tmp_path, [paths[0], stray / "abundance.tsv"])  # s9 is not a metadata sample
    assert result.returncode != 0 and "Unknown/duplicate MAG abundance sample: s9" in result.stderr
    result = matrix(tmp_path, [paths[0], paths[0]])  # the same sample twice
    assert result.returncode != 0 and "Unknown/duplicate MAG abundance sample: s1" in result.stderr


def test_abundance_that_disagrees_with_the_taxonomy_still_fails(tmp_path):
    paths = project(tmp_path, mags=[])
    paths[0].write_text(COVERM_HEADER + "g1\t5.0\t1.0\t0.9\n")  # a MAG the empty taxonomy does not list
    result = matrix(tmp_path, paths)
    assert result.returncode != 0 and "Unknown/duplicate representative MAG: g1" in result.stderr
    (tmp_path / "second").mkdir()
    paths = project(tmp_path / "second", mags=[])
    (tmp_path / "second/taxonomy.tsv").write_text("mag_id\ttaxonomy\trelease\ng1\td__Bacteria\tr1\n")
    result = matrix(tmp_path / "second", paths)  # a representative without a CoverM row: missing is not zero
    assert result.returncode != 0 and "missing is not zero" in result.stderr
