"""The virus-MAG join counts KOs apart from other MAG annotations (goal audit-batch3 I1, after audit V11).

Since V11, ``mag_function.tsv`` types each row: ``KEGG_KO`` (eggNOG-mapper's ``KEGG_ko`` column or a KOfam
hit above its profile threshold), ``eggNOG_seed_ortholog`` (an eggNOG hit without a KO) or ``subject_id``
(a panel hit). The join counted every distinct (database, annotation) pair, so a seed ortholog counted
like a KO and a MAG with only seed orthologs was ``annotations_present``. Now ``mag_ko_count`` counts
distinct KO IDs, ``mag_other_annotation_count`` the other annotations, and ``function_status`` says
``ko_evidence``, ``seed_ortholog_or_similarity_only``, ``run_no_hit`` or ``not_run`` (from
``mag_function_status.tsv``; without it a MAG without rows stays ``no_annotations_or_not_assessed``).

The function and status tables are written by ``mag_deliver.functions`` itself from the synthetic
eggNOG-mapper 2.1.9 and KofamScan 1.3.0 tables of ``tests/test_mag_function_sets.py``; no tool is run.
"""

import csv
import importlib.util
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "workflow/scripts/integration/integrate_mag_virome.py"
sys.path.insert(0, str(SCRIPT.parent))


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


join = load("i1_mag_join", SCRIPT)
sets = load("i1_mag_function_sets", ROOT / "tests/test_mag_function_sets.py")
MAGS = list(sets.GENOMES)  # mag_ko, mag_seed, mag_nohit, mag_medium (outside the annotated set)


def read(path):
    with Path(path).open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def produced(tmp_path):
    """mag_function.tsv and mag_function_status.tsv as mag_annotation writes them.

    mag_ko: eggNOG KOs K00001 and K00002 on one protein, a seed ortholog on its other protein, KOfam
    K00001; mag_seed: an eggNOG hit without a KO; mag_nohit: annotated, no hit; mag_medium: not annotated.
    """
    result = sets.annotate(tmp_path, sets.predicted(tmp_path))
    return result / "mag_function.tsv", result / "mag_function_status.tsv"


def join_inputs(tmp_path):
    files = {
        "mag_abundance": "feature_id\ts1\n" + "".join(f"{m}\t5\n" for m in MAGS),
        "taxonomy": "mag_id\ttaxonomy\n" + "".join(f"{m}\td__Bacteria\n" for m in MAGS),
        "virus_abundance": "sample_id\tvotu\ttpm\ns1\tv1\t8\n",
        "evidence": "virus_id\tdatabase_mode\tnative_prediction\n"
        + "".join(f'v1\tcustom_MAG_genome\t{{"Host genome": "{m}.fa"}}\n' for m in MAGS),
    }
    paths = {}
    for name, text in files.items():
        paths[name] = tmp_path / f"{name}.tsv"
        paths[name].write_text(text)
    return paths


def by_mag(out):
    return {r["mag_id"]: r for r in read(out / "virus_mag_by_sample.tsv")}


def run_join(tmp_path, function, *extra):
    paths = join_inputs(tmp_path)
    out = tmp_path / "join"
    join.host_join(
        paths["evidence"],
        paths["mag_abundance"],
        paths["virus_abundance"],
        paths["taxonomy"],
        function,
        out,
        *extra,
    )
    return out


def test_kos_are_counted_apart_from_seed_orthologs(tmp_path):
    function, _ = produced(tmp_path)
    rows = by_mag(run_join(tmp_path, function))
    got = {
        m: (r["mag_ko_count"], r["mag_other_annotation_count"], r["mag_function_count"])
        for m, r in rows.items()
    }
    # mag_ko: K00001 (eggNOG and KOfam) and K00002 are two KOs; the seed ortholog of its protein
    # without a KO is the one other annotation; four (database, annotation) pairs in all.
    assert got == {
        "mag_ko": ("2", "1", "4"),
        "mag_seed": ("0", "1", "1"),
        "mag_nohit": ("0", "0", "0"),
        "mag_medium": ("0", "0", "0"),
    }
    assert rows["mag_ko"]["function_status"] == "ko_evidence"
    # A MAG with only eggNOG seed orthologs is not a MAG with function annotations like a KO.
    assert rows["mag_seed"]["function_status"] == "seed_ortholog_or_similarity_only"
    assert {rows[m]["function_status"] for m in ("mag_nohit", "mag_medium")} == {
        "no_annotations_or_not_assessed"
    }


def test_status_table_tells_annotated_without_hit_from_not_annotated(tmp_path):
    function, status = produced(tmp_path)
    rows = by_mag(run_join(tmp_path, function, status))
    assert {m: r["function_status"] for m, r in rows.items()} == {
        "mag_ko": "ko_evidence",
        "mag_seed": "seed_ortholog_or_similarity_only",
        "mag_nohit": "run_no_hit",
        "mag_medium": "not_run",
    }


def test_function_evidence_names_the_annotation_type(tmp_path):
    function, _ = produced(tmp_path)
    out = run_join(tmp_path, function)
    evidence = [
        (r["mag_id"], r["database"], r["annotation"], r["annotation_type"])
        for r in read(out / "mag_function_evidence.tsv")
    ]
    assert evidence == [
        ("mag_ko", "KOfam", "K00001", "KEGG_KO"),
        ("mag_ko", "eggNOG", "1234.SEED_B", "eggNOG_seed_ortholog"),
        ("mag_ko", "eggNOG", "K00001", "KEGG_KO"),
        ("mag_ko", "eggNOG", "K00002", "KEGG_KO"),
        ("mag_seed", "eggNOG", "1234.SEED_C", "eggNOG_seed_ortholog"),
    ]


def test_a_function_table_without_annotation_type_is_refused(tmp_path):
    # Written before V11: the seed ortholog of every eggNOG hit sat in `annotation`, untyped.
    old = tmp_path / "old_function.tsv"
    old.write_text("mag_id\tdatabase\tannotation\nmag_ko\teggNOG\t1234.SEED_A\n")
    with pytest.raises(ValueError, match="no annotation_type column"):
        run_join(tmp_path, old)


def test_status_and_function_tables_that_disagree_are_refused(tmp_path):
    function, status = produced(tmp_path)
    rows = read(status)
    for row in rows:
        if row["mag_id"] == "mag_seed":
            row["state"] = "run_no_hit"  # but mag_function.tsv has its seed ortholog
    with status.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    with pytest.raises(ValueError, match="disagree for MAG mag_seed"):
        run_join(tmp_path, function, status)


def test_cli_reads_the_status_table_and_records_it_as_an_input(tmp_path):
    function, status = produced(tmp_path)
    paths = join_inputs(tmp_path)
    out = tmp_path / "join"
    command = [sys.executable, str(SCRIPT), "hosts"]
    for key in ("evidence", "mag_abundance", "virus_abundance", "taxonomy"):
        command += ["--" + key.replace("_", "-"), str(paths[key])]
    command += ["--function", str(function), "--function-status", str(status), "--output", str(out)]
    command += ["--provenance", str(tmp_path / "join.provenance.json")]
    result = subprocess.run(command, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    assert by_mag(out)["mag_nohit"]["function_status"] == "run_no_hit"
    assert str(status.resolve()) in (tmp_path / "join.provenance.json").read_text()


@pytest.mark.skipif(shutil.which("snakemake") is None, reason="Snakemake is not installed")
def test_the_join_reads_mag_annotations_status_table_only_with_its_function_table():
    pf = load("i1_plan_fingerprint", ROOT / "scripts/plan_fingerprint.py")
    explicit = dict(pf.ALONE_PARAMETERS["mag_virus_integration"])
    own = {key: value for key, value in explicit.items() if key != "mag_function"}
    modules = {
        "mag_annotation": {"enabled": True, "parameters": pf.ALONE_PARAMETERS["mag_annotation"]},
        "mag_virus_integration": {"enabled": True, "parameters": own},
    }

    def join_job(modules):
        record = pf.fingerprint("i1", modules)
        assert record["status"] == "ok", record
        return next(job for job in record["jobs"] if job["rule"] == "mag_virus_join")

    job = join_job(modules)
    results = "<PROJECT>/runs/a/results/mag_annotation"
    assert (
        f"--function {results}/mag_function.tsv --function-status {results}/mag_function_status.tsv"
        in job["command"]
    )
    assert f"{results}/mag_function_status.tsv" in job["input"]
    # An explicit function table comes without mag_annotation's status record.
    modules["mag_virus_integration"]["parameters"] = explicit
    assert "--function-status" not in join_job(modules)["command"]
