"""Risk R17: a repeated id in a one-row-per-id table is refused, and host names are matched as intended."""

import csv
import importlib.util
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "workflow/scripts"


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


source = load("r17_source_functions", SCRIPTS / "tables/source_functions.py")
sys.path.insert(0, str(SCRIPTS / "summary"))
sys.path.insert(0, str(SCRIPTS / "integration"))
import source_branches as branch  # noqa: E402


def test_genomad_repeated_sequence_is_refused(tmp_path):
    # The second row used to replace the first without a word.
    table = tmp_path / "taxonomy.tsv"
    table.write_text(
        "seq_name\tlineage\tagreement\ttaxid\n"
        "v1\tViruses;Duplodnaviria\t1.0\t1\n"
        "v1\tViruses;Monodnaviria\t0.5\t2\n"
    )
    with pytest.raises(ValueError, match="Duplicate geNomad seq_name: v1"):
        source.read_genomad(table)
    table.write_text("seq_name\tlineage\tagreement\ttaxid\nv1\tViruses;Duplodnaviria\t1.0\t1\n")
    assert set(source.read_genomad(table)) == {"v1"}


def test_phabox_repeated_accession_is_refused(tmp_path):
    table = tmp_path / "phabox.tsv"
    table.write_text("Accession\tLineage\tTYPE\nv1\t-\tvirulent\nv1\t-\ttemperate\n")
    with pytest.raises(ValueError, match="Duplicate PhaBOX Accession: v1"):
        source.read_phabox(table)
    table.write_text("Accession\tLineage\tTYPE\nv1\t-\tvirulent\nv2\t-\ttemperate\n")
    assert source.read_phabox(table)["v2"]["phabox_lifestyle"] == "temperate"


def test_policy_comparison_refuses_a_repeated_votu(tmp_path):
    primary = tmp_path / "primary.tsv"
    strict = tmp_path / "strict.tsv"
    primary.write_text("vOTU\tS1\nv1\t1\nv1\t5\nv2\t2\n")
    strict.write_text("vOTU\tS1\nv1\t0\nv2\t2\n")
    result = subprocess.run(
        [
            sys.executable,
            str(SCRIPTS / "abundance/compare_policies.py"),
            "--primary",
            str(primary),
            "--strict",
            str(strict),
            "--output",
            str(tmp_path / "out.tsv"),
        ],
        capture_output=True,
        text=True,
    )
    assert result.returncode != 0 and "Duplicate vOTU" in result.stderr
    assert not (tmp_path / "out.tsv").exists()


def test_candidatus_is_not_a_genus():
    # "species:Candidatus Pelagibacter ubique" used to give the genus "Candidatus", so every
    # Candidatus host agreed with every other one and none agreed with its GTDB name.
    assert branch.host_genus("species:Candidatus Pelagibacter ubique") == "Pelagibacter"
    assert branch.host_genus("genus:Candidatus Pelagibacter") == "Pelagibacter"
    assert branch.host_genus("d__Bacteria;g__Candidatus Pelagibacter") == "Pelagibacter"
    assert branch.host_genus("species:Escherichia coli") == "Escherichia"
    assert branch.host_genus("d__Bacteria;g__Pseudomonas_E") == "Pseudomonas"
    assert branch.host_genus("species:Candidatus") == ""


def test_custom_database_host_matches_a_mag_whatever_its_extension(tmp_path):
    join = load("r17_mag_join", SCRIPTS / "integration/integrate_mag_virome.py")
    matrix = tmp_path / "matrix.tsv"
    matrix.write_text("feature_id\ts1\ng1\t12\ng2.fna\t3\n")
    taxonomy = tmp_path / "taxonomy.tsv"
    taxonomy.write_text("mag_id\ttaxonomy\ng1\td__Bacteria\ng2.fna\td__Bacteria\n")
    virus = tmp_path / "virus.tsv"
    virus.write_text("sample_id\tvotu\ttpm\ns1\tv1\t8\n")
    function = tmp_path / "function.tsv"
    function.write_text("mag_id\tdatabase\tannotation\tannotation_type\n")
    evidence = tmp_path / "host.tsv"
    with evidence.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["virus_id", "database_mode", "native_prediction"])
        # .fna used to be left on, so this call was reported as "not a project MAG".
        for host in ("g1.fna", "g1.fasta", "g2.fna", "g3.fna"):
            writer.writerow(["v1", "custom_MAG_genome", '{"Host genome": "%s"}' % host])
    out = tmp_path / "join"
    join.host_join(evidence, matrix, virus, taxonomy, function, out)
    with (out / "virus_mag_by_sample.tsv").open() as handle:
        joined = [row["mag_id"] for row in csv.DictReader(handle, delimiter="\t")]
    # A MAG whose own id ends in .fna is matched as written, not stripped.
    assert sorted(joined) == ["g1", "g1", "g2.fna"]
    with (out / "host_predictions_not_MAG_specific.tsv").open() as handle:
        assert len(list(csv.DictReader(handle, delimiter="\t"))) == 1
