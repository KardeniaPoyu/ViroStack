"""Audit V11: MAG function tables name the MAG set they cover and keep four states apart.

CoverM abundance covers every dRep representative; proteins are predicted (and annotated) only for
the representatives that mag_quality labelled ``hq_marker_candidate``. The function tables now say so
(``mag_set``, ``in_mag_set``), take proportions over that set, and keep apart per MAG and database:
``not_run`` (with its reason), ``run_no_hit``, ``ko_evidence`` and ``seed_ortholog_only``. KOs come
from eggNOG-mapper's ``KEGG_ko`` column, never from its seed ortholog.

The fixtures have two quality tiers (hq_marker_candidate True/False) and two tools (eggNOG, KOfam).
The eggNOG table follows eggNOG-mapper 2.1.9 (``##`` comments, a ``#query`` header, ``KEGG_ko`` as
``ko:K00001,ko:K00002`` or ``-``); the KOfam table follows KofamScan 1.3.0 ``detail-tsv`` (``*`` marks a
hit above the profile threshold). No real Prodigal, eggNOG-mapper or KofamScan is run.
"""

import csv
import hashlib
import importlib.util
import json
from pathlib import Path
import subprocess
import sys

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts/mag"))
sys.path.insert(0, str(ROOT / "workflow/scripts/integration"))
DELIVER = ROOT / "workflow/scripts/integration/mag_deliver.py"


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


mag = load("mag_operations_v11", ROOT / "workflow/scripts/mag/operations.py")
deliver = load("mag_deliver_v11", DELIVER)

SET = "representatives_hq_marker_candidate"
# name -> hq_marker_candidate label and contigs (each contig gets two predicted proteins)
GENOMES = {
    "mag_ko": ("True", ["c1"]),
    "mag_seed": ("True", ["c2"]),
    "mag_nohit": ("True", ["c3"]),
    "mag_medium": ("False", ["c4"]),
}
EGGNOG_HEADER = (
    "#query\tseed_ortholog\tevalue\tscore\teggNOG_OGs\tmax_annot_lvl\tCOG_category\tDescription\t"
    "Preferred_name\tGOs\tEC\tKEGG_ko\tKEGG_Pathway\tKEGG_Module\tKEGG_Reaction\tKEGG_rclass\tBRITE\t"
    "KEGG_TC\tCAZy\tBiGG_Reaction\tPFAMs"
)


def rows(path):
    with Path(path).open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def eggnog_row(query, seed, ko):
    values = [query, seed, "1e-50", "200.0", "COG0001@1|root", "1|root", "C", "desc", "-", "-", "-", ko]
    return "\t".join(values + ["-"] * 9)


def write_eggnog(path, body):
    # eggNOG-mapper 2.1.9 annotations: comment lines, header, rows, trailing comments.
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        "## Mon Nov 17 10:00:00 2026\n## emapper-2.1.9\n## emapper.py -i proteins.faa\n##\n"
        + EGGNOG_HEADER
        + "\n"
        + "".join(line + "\n" for line in body)
        + "## 3 queries scanned\n## Total time (seconds): 1.0\n"
    )


def write_kofam(path, body):
    # KofamScan 1.3.0 detail-tsv: two header lines; `*` marks a hit above the KO's threshold.
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        '#\tgene name\tKO\tthrshld\tscore\tE-value\t"KO definition"\n'
        "#\t---------\t------\t-------\t------\t---------\t-------------\n"
        + "".join(line + "\n" for line in body)
    )


def predicted(tmp_path, annotated_set=None):
    """Representatives of two quality tiers through operations.orfs with a stand-in Prodigal."""
    genomes = tmp_path / "representatives"
    genomes.mkdir()
    quality = []
    for name, (hq, contigs) in GENOMES.items():
        path = genomes / f"{name}.fa"
        path.write_text("".join(f">{c}\nATGAAATAA\n" for c in contigs))
        quality.append(
            {
                "mag_id": name,
                "completeness": "95" if hq == "True" else "60",
                "contamination": "1" if hq == "True" else "8",
                "selected": "True",
                "hq_marker_candidate": hq,
                "genome_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
            }
        )
    table = tmp_path / "quality.tsv"
    with table.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(quality[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(quality)
    parameters = {}
    for module in ("mag_binning", "mag_quality", "mag_catalog", "mag_abundance", "mag_annotation"):
        parameters.update(yaml.safe_load((ROOT / "config/modules" / f"{module}.yaml").read_text()))
    parameters.update(id_prefix="example")
    if annotated_set:
        parameters["annotated_set"] = annotated_set
    cfg = {
        "parameters": parameters,
        "samples": ["s1"],
        "assemblies": {},
        "reads": {},
        "representatives_genomes": str(genomes),
        "quality_table": str(table),
    }
    pipeline = mag.Pipeline(cfg, tmp_path, 1)
    called = []

    def fake_prodigal(env, argv, stdout=None, **kwargs):
        argv = [str(a) for a in argv]
        called.append(Path(argv[argv.index("-i") + 1]).stem)
        contigs = [
            line[1:] for line in Path(argv[argv.index("-i") + 1]).read_text().split() if line[0] == ">"
        ]
        Path(argv[argv.index("-a") + 1]).write_text(
            "".join(f">{c}_{i}\nMK\n" for c in contigs for i in (1, 2))
        )

    pipeline.run = fake_prodigal
    out = tmp_path / "orfs"
    out.mkdir()
    pipeline.orfs(out)
    # Default: only the hq_marker_candidate representatives get proteins; all_representatives: every one.
    assert sorted(called) == (
        sorted(GENOMES) if annotated_set == "all_representatives" else ["mag_ko", "mag_nohit", "mag_seed"]
    )
    return out


def annotate(tmp_path, out, kofam=True):
    eggnog = tmp_path / "eggnog/mag.emapper.annotations"
    write_eggnog(
        eggnog,
        [
            eggnog_row("mag_ko__c1_1", "1234.SEED_A", "ko:K00001,ko:K00002"),
            eggnog_row("mag_ko__c1_2", "1234.SEED_B", "-"),
            eggnog_row("mag_seed__c2_1", "1234.SEED_C", "-"),
        ],
    )
    sources = {"panels": {}, "eggnog": str(eggnog)}
    if kofam:
        table = tmp_path / "kofam/kofam.tsv"
        write_kofam(
            table,
            [
                '*\tmag_ko__c1_1\tK00001\t100.0\t250.1\t1.2e-70\t"alcohol dehydrogenase"',
                '\tmag_seed__c2_1\tK00003\t300.0\t20.5\t0.01\t"below threshold"',
            ],
        )
        sources["kofam"] = str(table)
    result = tmp_path / "results"
    deliver.functions(
        out / "protein_to_mag.tsv",
        sources,
        result / "mag_function.tsv",
        out / "orf_mag_set.tsv",
        out / "orf_status.tsv",
        result / "mag_function_status.tsv",
        result / "mag_function_summary.tsv",
    )
    return result


def test_orfs_name_the_annotated_set_and_every_representative(tmp_path):
    out = predicted(tmp_path)
    status = rows(out / "orf_status.tsv")[0]
    assert (status["mag_set"], status["mags_in_set"], status["representatives"]) == (SET, "3", "4")
    assert status["proteins"] == "6" and status["status"] == "computed"
    assert {
        r["mag_id"]: (r["hq_marker_candidate"], r["annotated"], r["proteins"])
        for r in rows(out / "orf_mag_set.tsv")
    } == {
        "mag_ko": ("True", "true", "2"),
        "mag_seed": ("True", "true", "2"),
        "mag_nohit": ("True", "true", "2"),
        "mag_medium": ("False", "false", "0"),
    }


def test_eggnog_kos_come_from_kegg_ko_never_from_the_seed_ortholog(tmp_path):
    result = annotate(tmp_path, predicted(tmp_path))
    table = rows(result / "mag_function.tsv")
    assert {r["mag_set"] for r in table} == {SET}
    eggnog = [
        (r["protein_id"], r["annotation"], r["annotation_type"], r["evidence"])
        for r in table
        if r["database"] == "eggNOG"
    ]
    assert eggnog == [
        ("mag_ko__c1_1", "K00001", "KEGG_KO", "orthology_annotation"),
        ("mag_ko__c1_1", "K00002", "KEGG_KO", "orthology_annotation"),
        ("mag_ko__c1_2", "1234.SEED_B", "eggNOG_seed_ortholog", "seed_ortholog_only"),
        ("mag_seed__c2_1", "1234.SEED_C", "eggNOG_seed_ortholog", "seed_ortholog_only"),
    ]
    kos = {r["annotation"] for r in table if r["annotation_type"] == "KEGG_KO"}
    assert kos == {"K00001", "K00002"} and not any(k.startswith("1234.") for k in kos)
    native = json.loads(table[0]["native_scores"])
    assert native["seed_ortholog"] == "1234.SEED_A" and native["KEGG_ko"] == "ko:K00001,ko:K00002"
    kofam = [
        (r["protein_id"], r["annotation"], r["annotation_type"]) for r in table if r["database"] == "KOfam"
    ]
    assert kofam == [("mag_ko__c1_1", "K00001", "KEGG_KO")]  # the below-threshold line is no hit


def test_each_mag_and_tool_is_not_run_no_hit_ko_or_seed_only(tmp_path):
    result = annotate(tmp_path, predicted(tmp_path))
    status = {(r["mag_id"], r["database"]): r for r in rows(result / "mag_function_status.tsv")}
    assert len(status) == 8 and {r["mag_set"] for r in status.values()} == {SET}
    assert {k: (r["state"], r["not_run_reason"]) for k, r in status.items()} == {
        ("mag_ko", "eggNOG"): ("ko_evidence", ""),
        ("mag_ko", "KOfam"): ("ko_evidence", ""),
        ("mag_seed", "eggNOG"): ("seed_ortholog_only", ""),
        ("mag_seed", "KOfam"): ("run_no_hit", ""),
        ("mag_nohit", "eggNOG"): ("run_no_hit", ""),
        ("mag_nohit", "KOfam"): ("run_no_hit", ""),
        ("mag_medium", "eggNOG"): ("not_run", "outside_annotated_set"),
        ("mag_medium", "KOfam"): ("not_run", "outside_annotated_set"),
    }
    ko = status["mag_ko", "eggNOG"]
    assert (ko["proteins"], ko["proteins_with_hit"], ko["proteins_with_ko"]) == ("2", "2", "1")
    assert (ko["proteins_seed_ortholog_only"], ko["ko_count"]) == ("1", "2")
    seed = status["mag_seed", "eggNOG"]
    assert (seed["proteins_with_hit"], seed["proteins_with_ko"], seed["ko_count"]) == ("1", "0", "0")
    medium = status["mag_medium", "eggNOG"]
    assert (medium["in_mag_set"], medium["proteins"], medium["proteins_with_hit"]) == ("false", "0", "NA")
    assert status["mag_ko", "KOfam"]["proteins_seed_ortholog_only"] == "NA"


def test_proportions_are_over_the_annotated_set_not_all_representatives(tmp_path):
    result = annotate(tmp_path, predicted(tmp_path))
    summary = {r["database"]: r for r in rows(result / "mag_function_summary.tsv")}
    eggnog, kofam = summary["eggNOG"], summary["KOfam"]
    assert (eggnog["mag_set"], eggnog["mags_in_set"], eggnog["representatives"]) == (SET, "3", "4")
    assert [eggnog[k] for k in ("not_run", "run_no_hit", "seed_ortholog_only", "ko_evidence")] == [
        "0",
        "1",
        "1",
        "1",
    ]
    # 1 of the 3 annotated MAGs, not 1 of the 4 representatives that carry abundance
    assert (eggnog["fraction_with_ko"], eggnog["fraction_with_hit"]) == ("0.333333", "0.666667")
    assert [kofam[k] for k in ("run_no_hit", "seed_ortholog_only", "ko_evidence")] == ["2", "0", "1"]
    assert (kofam["fraction_with_ko"], kofam["fraction_with_hit"]) == ("0.333333", "0.333333")


def test_a_tool_that_was_not_selected_is_not_run_not_no_hit(tmp_path):
    result = annotate(tmp_path, predicted(tmp_path), kofam=False)
    status = {(r["mag_id"], r["database"]): r for r in rows(result / "mag_function_status.tsv")}
    assert (status["mag_ko", "KOfam"]["state"], status["mag_ko", "KOfam"]["not_run_reason"]) == (
        "not_run",
        "tool_not_enabled",
    )
    assert status["mag_medium", "KOfam"]["not_run_reason"] == "outside_annotated_set"
    kofam = {r["database"]: r for r in rows(result / "mag_function_summary.tsv")}["KOfam"]
    assert (kofam["enabled"], kofam["not_run"], kofam["fraction_with_ko"]) == ("false", "3", "NA")
    assert not [r for r in rows(result / "mag_function.tsv") if r["database"] == "KOfam"]


def test_an_eggnog_table_without_kegg_ko_is_refused(tmp_path):
    out = predicted(tmp_path)
    eggnog = tmp_path / "old.annotations"
    eggnog.write_text("#query\tseed_ortholog\tevalue\nmag_ko__c1_1\t1234.SEED_A\t1e-50\n")
    with pytest.raises(ValueError, match="lack column.*KEGG_ko"):
        deliver.functions(
            out / "protein_to_mag.tsv",
            {"panels": {}, "eggnog": str(eggnog)},
            tmp_path / "f.tsv",
            out / "orf_mag_set.tsv",
            out / "orf_status.tsv",
            tmp_path / "s.tsv",
            tmp_path / "m.tsv",
        )


def test_function_command_writes_three_tables_and_records_the_set_inputs(tmp_path):
    out = predicted(tmp_path)
    eggnog = tmp_path / "eggnog/mag.emapper.annotations"
    write_eggnog(eggnog, [eggnog_row("mag_ko__c1_1", "1234.SEED_A", "ko:K00001")])
    inputs = {
        "mapping": str(out / "protein_to_mag.tsv"),
        "mag_set": str(out / "orf_mag_set.tsv"),
        "orf_status": str(out / "orf_status.tsv"),
        "sources": {"panels": {}, "eggnog": str(eggnog)},
    }
    result = subprocess.run(
        [
            sys.executable,
            str(DELIVER),
            "functions",
            "--inputs",
            json.dumps(inputs),
            "--output",
            str(tmp_path / "mag_function.tsv"),
            "--status-output",
            str(tmp_path / "mag_function_status.tsv"),
            "--summary-output",
            str(tmp_path / "mag_function_summary.tsv"),
            "--provenance",
            str(tmp_path / "provenance.json"),
        ],
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stderr
    recorded = {
        Path(i["path"]).name for i in json.loads((tmp_path / "provenance.json").read_text())["inputs"]
    }
    assert recorded == {"protein_to_mag.tsv", "orf_mag_set.tsv", "orf_status.tsv", "mag.emapper.annotations"}
    assert rows(tmp_path / "mag_function.tsv")[0]["annotation"] == "K00001"
    assert len(rows(tmp_path / "mag_function_status.tsv")) == 8


def test_a_set_mag_without_predicted_proteins_is_not_run_with_its_reason(tmp_path):
    # Prodigal found no gene in the one annotated MAG: the tools wrote their no-protein notes.
    out = tmp_path / "orfs"
    out.mkdir()
    (out / "protein_to_mag.tsv").write_text("protein_id\tmag_id\tcontig_id\n")
    (out / "orf_mag_set.tsv").write_text(
        "mag_id\thq_marker_candidate\tannotated\tproteins\nempty\tTrue\ttrue\t0\nlow\tFalse\tfalse\t0\n"
    )
    (out / "orf_status.tsv").write_text(
        "status\tproteins\tinterpretation\tmag_set\tmags_in_set\trepresentatives\n"
        f"observed_zero_proteins\t0\tmarker_quality_candidates_only;not_MIMAG_HQ\t{SET}\t1\t2\n"
    )
    note = "# no_proteins; annotation not run\n"
    (tmp_path / "eggnog.tsv").write_text(note)
    (tmp_path / "kofam.tsv").write_text(note)
    deliver.functions(
        out / "protein_to_mag.tsv",
        {"panels": {}, "eggnog": str(tmp_path / "eggnog.tsv"), "kofam": str(tmp_path / "kofam.tsv")},
        tmp_path / "f.tsv",
        out / "orf_mag_set.tsv",
        out / "orf_status.tsv",
        tmp_path / "s.tsv",
        tmp_path / "m.tsv",
    )
    status = {(r["mag_id"], r["database"]): r["not_run_reason"] for r in rows(tmp_path / "s.tsv")}
    assert status == {
        ("empty", "eggNOG"): "no_predicted_proteins",
        ("empty", "KOfam"): "no_predicted_proteins",
        ("low", "eggNOG"): "outside_annotated_set",
        ("low", "KOfam"): "outside_annotated_set",
    }
    assert rows(tmp_path / "f.tsv") == []
    assert {r["database"]: r["not_run"] for r in rows(tmp_path / "m.tsv")} == {"eggNOG": "1", "KOfam": "1"}


def test_default_annotated_set_is_the_hq_marker_subset():
    template = yaml.safe_load((ROOT / "config/modules/mag_annotation.yaml").read_text())
    assert template["annotated_set"] == "hq_marker_candidate"


def test_all_representatives_are_annotated_and_denominators_cover_all(tmp_path):
    out = predicted(tmp_path, "all_representatives")
    status = rows(out / "orf_status.tsv")[0]
    assert (status["mag_set"], status["mags_in_set"], status["representatives"]) == (
        "representatives_all",
        "4",
        "4",
    )
    assert status["proteins"] == "8" and status["status"] == "computed"
    assert "not_MIMAG_HQ" in status["interpretation"]
    assert {r["mag_id"]: (r["annotated"], r["proteins"]) for r in rows(out / "orf_mag_set.tsv")} == {
        name: ("true", "2") for name in GENOMES
    }
    result = annotate(tmp_path, out)
    assert {r["mag_set"] for r in rows(result / "mag_function.tsv")} == {"representatives_all"}
    status_rows = rows(result / "mag_function_status.tsv")
    assert {r["mag_set"] for r in status_rows} == {"representatives_all"}
    assert {r["in_mag_set"] for r in status_rows} == {"true"}
    assert {r["state"] for r in status_rows if r["mag_id"] == "mag_medium"} == {"run_no_hit"}
    eggnog = {r["database"]: r for r in rows(result / "mag_function_summary.tsv")}["eggNOG"]
    assert (eggnog["mag_set"], eggnog["mags_in_set"], eggnog["representatives"]) == (
        "representatives_all",
        "4",
        "4",
    )
    # 1 of the 4 annotated MAGs carries a KO
    assert eggnog["fraction_with_ko"] == "0.25"


def test_an_unknown_annotated_set_is_refused(tmp_path):
    with pytest.raises(ValueError, match="annotated_set"):
        predicted(tmp_path, "everything")
