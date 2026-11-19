"""examples/mock15/compare.py on hand-made run tables (no workflow code, no real data)."""

from __future__ import annotations

import copy
import importlib.util
import json
from pathlib import Path

import pytest
import yaml

REPO = Path(__file__).resolve().parents[1]
EXAMPLE = REPO / "examples" / "mock15"
SAMPLE = "ERR10359658"

spec = importlib.util.spec_from_file_location("mock15_compare", EXAMPLE / "compare.py")
compare = importlib.util.module_from_spec(spec)
spec.loader.exec_module(compare)

EXPECTED = compare.load_expected(EXAMPLE / "expected.yaml")
GENOMES = {g["name"]: g for g in EXPECTED["genomes"]}


def ref(name: str) -> str:
    return GENOMES[name]["reference_ids"][0]


def full_hit(rep: str, name: str, length: int, pident: float = 99.9, fraction: float = 0.99) -> list[str]:
    """One HSP: the whole representative aligned to `fraction` of the genome."""
    slen = GENOMES[name]["length_bp"]
    return [rep, ref(name), pident, length, 1, length, 1, int(slen * fraction), length, slen]


def good_run() -> dict:
    """Every scored genome recovered as expected; TPM follows the paper's library-3 depth."""
    reps, hits, tpm, checkv = {}, [], {}, {}
    plan = [
        ("vB_Vpa_sm033", 0.999, 211, "High-quality"),
        ("DSS3_PM1", 0.985, 532, "Complete"),
        ("PARMAL1", 0.975, 284, "High-quality"),
        ("KUW1", 0.998, 49, "High-quality"),
        ("vB_Eco_mar003J3", 0.84, 423, "Medium-quality"),
    ]
    for i, (name, fraction, depth, quality) in enumerate(plan, 1):
        rep = f"v{i}"
        length = int(GENOMES[name]["length_bp"] * fraction)
        reps[rep] = length
        hits.append(full_hit(rep, name, length, fraction=fraction))
        tpm[rep] = depth * 100.0
        checkv[rep] = quality
    reps["v9"] = 3000  # a host fragment: no hit to any mock genome
    tpm["v9"] = 5.0
    checkv["v9"] = "Not-determined"
    return {"reps": reps, "hits": hits, "tpm": tpm, "checkv": checkv}


def record_policy(run: Path, policy: str | None) -> None:
    """The effective configuration a run records, with its viral_abundance.default_policy (None: a
    configuration that names none, read as breadth_filtered since B4-D5)."""
    attempt = run / "provenance" / "attempts" / "a1"
    attempt.mkdir(parents=True, exist_ok=True)
    (run / "provenance" / "latest-attempt.json").write_text(json.dumps({"attempt": "a1"}))
    parameters = {"coverm_policies": [] if policy in ("breadth_filtered", None) else [policy]}
    if policy is not None:
        parameters["default_policy"] = policy
    modules = {"viral_abundance": {"enabled": True, "parameters": parameters}}
    (attempt / "effective-config.json").write_text(json.dumps({"modules": modules}))


def write_run(root: Path, data: dict, policy: str = "primary") -> tuple[Path, Path]:
    run = root / "run"
    record_policy(run, policy)
    catalog = run / "results" / "viral_catalog"
    quality = run / "results" / "viral_quality" / SAMPLE
    abundance = run / "results" / "viral_abundance"
    if policy != "breadth_filtered":
        abundance = abundance / f"coverm_{policy}"
    for d in (catalog, quality, abundance):
        d.mkdir(parents=True, exist_ok=True)
    (catalog / "representatives.fna").write_text(
        "".join(f">{rep} len={n}\n{'A' * n}\n" for rep, n in data["reps"].items())
    )
    members = ["joint_id\tsample_id\toriginal_id\tlength"]
    members += [f"{rep}\t{SAMPLE}\tk141_{rep}\t{n}" for rep, n in data["reps"].items()]
    (catalog / "members.tsv").write_text("\n".join(members) + "\n")
    decisions = ["contig_id\tcheckv_quality\tcompleteness\tcontamination"]
    decisions += [f"k141_{rep}\t{q}\t95.0\t0" for rep, q in data["checkv"].items()]
    (quality / "decisions.tsv").write_text("\n".join(decisions) + "\n")
    tpm = [f"vOTU\t{SAMPLE}"] + [f"{rep}\t{value}" for rep, value in data["tpm"].items()]
    (abundance / "votu_tpm.tsv").write_text("\n".join(tpm) + "\n")
    hits = root / "hits.tsv"
    hits.write_text("".join("\t".join(map(str, h + [0.0, 1000])) + "\n" for h in data["hits"]))
    return run, hits


def run_score(tmp_path: Path, data: dict, expected: dict | None = None) -> dict:
    run, hits = write_run(tmp_path, data)
    return compare.score(run, hits, expected or EXPECTED)


def check(report: dict, name: str) -> dict:
    return next(c for c in report["checks"] if c["check"] == name)


def genome(report: dict, name: str) -> dict:
    return next(g for g in report["genomes"] if g["name"] == name)


def test_matching_run_passes_every_check(tmp_path):
    report = run_score(tmp_path, good_run())
    assert report["passed"], report["checks"]
    assert genome(report, "vB_Vpa_sm033")["observed"] == "near_complete"
    assert genome(report, "vB_Eco_mar003J3")["observed"] == "partial"
    assert genome(report, "HP1")["observed"] == "missed"
    assert report["report_only"]["unassigned_votu_ids"] == ["v9"]


def test_cli_exit_codes_and_json(tmp_path):
    run, hits = write_run(tmp_path, good_run())
    out = tmp_path / "report.json"
    assert compare.main(["--run", str(run), "--hits", str(hits), "--json", str(out)]) == 0
    assert json.loads(out.read_text())["passed"] is True
    (run / "results" / "viral_abundance" / "coverm_primary" / "votu_tpm.tsv").unlink()
    assert compare.main(["--run", str(run), "--hits", str(hits)]) == 2


def test_too_few_near_complete_genomes_is_a_difference(tmp_path):
    data = good_run()
    for i in (0, 2):  # sm033 and PARMAL1 assembled to only 60%
        rep, r, p, length, qs, qe, ss, se, ql, sl = data["hits"][i]
        data["hits"][i] = [rep, r, p, length, qs, qe, ss, int(sl * 0.6), ql, sl]
    report = run_score(tmp_path, data)
    assert not check(report, "near_complete_recovery")["passed"]
    assert "2 of 4" in check(report, "near_complete_recovery")["detail"]
    run, hits = write_run(tmp_path, data)
    assert compare.main(["--run", str(run), "--hits", str(hits)]) == 1


def test_one_lost_near_complete_genome_is_within_tolerance(tmp_path):
    data = good_run()
    rep, r, p, length, qs, qe, ss, se, ql, sl = data["hits"][3]  # KUW1, the fragile one
    data["hits"][3] = [rep, r, p, length, qs, qe, ss, int(sl * 0.9), ql, sl]
    assert check(run_score(tmp_path, data), "near_complete_recovery")["passed"]


def test_vOTU_on_an_absent_genome_is_a_difference(tmp_path):
    data = good_run()
    data["reps"]["v7"] = 20000
    data["hits"].append(full_hit("v7", "HP1", 20000, fraction=0.6))
    data["tpm"]["v7"] = 10.0
    data["checkv"]["v7"] = "Medium-quality"
    report = run_score(tmp_path, data)
    assert not check(report, "absent_not_detected")["passed"]
    assert genome(report, "HP1")["votus"] == ["v7"]


def test_missing_recovered_genome_is_a_difference(tmp_path):
    data = good_run()
    data["hits"] = [h for h in data["hits"] if h[1] != ref("vB_Eco_mar003J3")]
    assert not check(run_score(tmp_path, data), "recovered_present")["passed"]


def test_checkv_class_outside_expected_set(tmp_path):
    data = good_run()
    data["checkv"]["v2"] = "Medium-quality"  # DSS3_PM1
    report = run_score(tmp_path, data)
    assert not check(report, "checkv_class")["passed"]
    assert "DSS3_PM1=Medium-quality" in check(report, "checkv_class")["detail"]


def test_rank_order_only_scores_pairs_two_fold_apart(tmp_path):
    data = good_run()
    # DSS3_PM1 (532) vs PARMAL1 (284) is under 2-fold: swapping them is not scored.
    data["tpm"]["v2"], data["tpm"]["v3"] = data["tpm"]["v3"], data["tpm"]["v2"]
    assert check(run_score(tmp_path, data), "abundance_rank")["passed"]
    # KUW1 (49) above vB_Vpa_sm033 (211) is a 4-fold pair out of order.
    data["tpm"]["v4"] = 1e6
    rank = check(run_score(tmp_path / "b", data), "abundance_rank")
    assert not rank["passed"]
    assert "KUW1" in rank["detail"]


def test_rank_with_no_recovered_genome_cannot_pass(tmp_path):
    data = good_run()
    data["tpm"] = {rep: 0.0 for rep in data["tpm"]}
    assert not check(run_score(tmp_path, data), "abundance_rank")["passed"]


def test_low_identity_and_chimeric_representatives_are_unassigned(tmp_path):
    data = good_run()
    data["reps"]["v7"] = 10000
    data["hits"].append(full_hit("v7", "vB_EcoS_swan01", 10000, pident=90.0))
    data["reps"]["v8"] = 10000  # half swan01, half SLUR29: no genome reaches 80% of the query
    data["hits"].append(["v8", ref("vB_EcoS_swan01"), 99, 5000, 1, 5000, 1, 5000, 10000, 50865])
    data["hits"].append(["v8", ref("vB_Eco_SLUR29"), 99, 5000, 5001, 10000, 1, 5000, 10000, 48466])
    data["tpm"].update(v7=1.0, v8=1.0)
    data["checkv"].update(v7="Low-quality", v8="Low-quality")
    report = run_score(tmp_path, data)
    assert {"v7", "v8"} <= set(report["report_only"]["unassigned_votu_ids"])
    assert genome(report, "vB_EcoS_swan01")["observed"] == "missed"


def test_circular_genome_split_at_origin_counts_as_one_representative(tmp_path):
    data = good_run()
    slen = GENOMES["KUW1"]["length_bp"]
    length = slen - 20
    data["reps"]["v4"] = length
    data["hits"][3] = ["v4", ref("KUW1"), 99.9, 30000, 1, 30000, slen - 29999, slen, length, slen]
    data["hits"].append(
        ["v4", ref("KUW1"), 99.9, length - 30000, 30001, length, 1, length - 30000, length, slen]
    )
    assert genome(run_score(tmp_path, data), "KUW1")["observed"] == "near_complete"


def test_identical_J1_J2_references_form_one_group(tmp_path):
    data = good_run()
    data["reps"]["v7"] = 50000
    data["hits"].append(["v7", "NC_048206.1", 100, 50000, 1, 50000, 1, 50000, 50000, 50343])
    data["hits"].append(["v7", "NC_048204.1", 100, 50000, 1, 50000, 1, 50000, 50000, 50343])
    data["tpm"]["v7"] = 1000.0
    data["checkv"]["v7"] = "High-quality"
    g = genome(run_score(tmp_path, data), "vB_Eco_mar001J1/J2")
    assert g["votus"] == ["v7"] and g["observed"] == "near_complete"


def test_covered_merges_overlaps():
    assert compare.covered([(1, 10), (5, 20), (30, 30)]) == 21
    assert compare.covered([]) == 0


def test_expected_categories_follow_the_cited_table_values():
    """near_complete = SPAdes single contig >= 97% (S6); absent = no reads in S4."""
    bar = EXPECTED["matching"]["near_complete_fraction"]
    for g in EXPECTED["genomes"]:
        assert g["length_bp"] > 0 and "lib3_read_depth" in g, g["name"]
        single = g.get("lib3_spades_longest_alignment_bp", 0) / g["length_bp"]
        if g["expect"] == "near_complete":
            assert single >= bar, g["name"]
        elif g["expect"] == "recovered":
            assert single < bar and g["lib3_spades_genome_fraction_percent"] > 90, g["name"]
        elif g["expect"] == "absent":
            assert g["lib3_read_coverage_percent"] < 1, g["name"]
    assert (
        sum(g["expect"] == "near_complete" for g in EXPECTED["genomes"])
        >= EXPECTED["tolerances"]["near_complete_min"]
    )


def test_expected_rejects_duplicate_reference_ids(tmp_path):
    bad = copy.deepcopy(EXPECTED)
    bad["genomes"][1]["reference_ids"] = list(bad["genomes"][0]["reference_ids"])
    path = tmp_path / "expected.yaml"
    path.write_text(yaml.safe_dump(bad))
    with pytest.raises(compare.InputError):
        compare.load_expected(path)
