"""Order-sensitive pairs of the vOTU catalog (decision B4-D3), the methods text (B4-D3, B4-D4) and the
`anicalc_script` warning under `unique_columns` (B4-D16 item 10).

The alignment rows are synthetic, built by `test_catalog_pair_ani.hsp` from BLAST trace-back strings;
clustering runs the vendored CheckV aniclust.
"""

import contextlib
import importlib.util
import io
import itertools
import json
import random
import runpy
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

from test_catalog_pair_ani import ANICLUST, BUILD, SELF, TOY, finish, hsp, stub_path, tsv  # noqa: F401

ROOT = Path(__file__).resolve().parents[1]
CATALOGS = ROOT / "workflow/scripts/catalogs"
sys.path.insert(0, str(CATALOGS))
sys.path.insert(0, str(ROOT / "workflow/scripts"))

# A (60 identical columns) outscores B (70 columns, 63 identical) where both cover T: bitscore first
# gives 100.00% identity, length first 93.00%; T is fully covered either way (as in
# test_catalog_pair_ani.test_a_pair_whose_outcome_depends_on_the_hsp_order_is_flagged).
SENSITIVE_L_T = [
    hsp("L", "T", 1, 1, "60", 200, 100, bitscore=111),
    hsp("L", "T", 101, 31, "3AC" * 7 + "42", 200, 100, bitscore=95),
]


def self_hit(name, length):
    return hsp(name, name, 1, 1, str(length), length, length)


def results(tmp_path, tag):
    return tmp_path / f"{tag}_results"


def test_audit_table_is_a_catalog_result_and_the_status_points_to_it(tmp_path, stub_path):
    groups, status = finish(tmp_path, "unique_columns", {"L": 180, "S": 100}, [SELF[0], *TOY, SELF[1]], "toy")
    out = results(tmp_path, "toy")
    assert groups == {"L": {"L"}, "S": {"S"}}
    assert status["pair_ani"]["audit"] == str(out / "pair_ani_audit.tsv")
    assert [(r["qname"], r["tname"], r["pid"]) for r in tsv(out / "pair_ani_audit.tsv")] == [
        ("L", "S", "94.0")
    ]
    assert not (Path(status["native_work"]) / "pair_ani_audit.tsv").exists()
    # no order-sensitive pair: nothing to rerun, the clustering cannot depend on an HSP order
    assert status["pair_ani"]["order_sensitive_pairs"] == 0
    check = status["pair_ani"]["order_sensitive_clustering"]
    assert (check["pairs"], check["rerun"], check["changes_clustering"]) == (0, False, False)


def test_an_order_sensitive_pair_that_decides_a_cluster_is_reported(tmp_path, stub_path):
    rows = [self_hit("L", 200), *SENSITIVE_L_T, self_hit("T", 100)]
    groups, status = finish(tmp_path, "unique_columns", {"L": 200, "T": 100}, rows, "changes")
    # L (longer) is the centroid; its edge to T meets the thresholds in the default order only
    assert groups == {"L": {"L", "T"}}
    pair = status["pair_ani"]
    assert pair["order_sensitive_pairs"] == 1
    check = pair["order_sensitive_clustering"]
    assert (check["pairs"], check["rerun"], check["changes_clustering"]) == (1, True, True)
    assert (check["votus"], check["votus_with_outcomes_reversed"]) == (1, 2)
    assert (check["clusters_differing"], check["sequences_moved"]) == (1, 1)
    reversed_clusters = Path(check["reversed_clusters"]).read_text().splitlines()
    assert sorted(reversed_clusters) == ["L\tL", "T\tT"]
    # the rerun gave the pair the minimum over the orders checked (93.00 %), below 95 %
    rerun_ani = tsv(Path(check["reversed_clusters"]).parent / "ani.order_reversed.tsv")
    assert [(r["qname"], r["tname"], r["pid"]) for r in rerun_ani] == [("L", "T", "93.0")]


def test_an_order_sensitive_pair_between_members_of_one_vOTU_changes_nothing(tmp_path, stub_path):
    # A (300 bp) takes L and T in full; whether L and T pass at 95 % does not matter to aniclust,
    # because L is never a centroid.
    rows = [
        self_hit("A", 300),
        hsp("A", "L", 1, 1, "200", 300, 200),
        hsp("A", "T", 1, 1, "100", 300, 100),
        self_hit("L", 200),
        *SENSITIVE_L_T,
        self_hit("T", 100),
    ]
    groups, status = finish(tmp_path, "unique_columns", {"A": 300, "L": 200, "T": 100}, rows, "same")
    assert groups == {"A": {"A", "L", "T"}}
    check = status["pair_ani"]["order_sensitive_clustering"]
    assert (check["pairs"], check["rerun"], check["changes_clustering"]) == (1, True, False)
    assert (check["clusters_differing"], check["sequences_moved"]) == (0, 0)
    assert check["votus"] == check["votus_with_outcomes_reversed"] == 1


def test_empty_catalog_writes_a_header_only_audit(tmp_path, stub_path):
    import pair_ani

    groups, status = finish(tmp_path, "unique_columns", {}, [], "empty")
    assert groups == {} and status["state"] == "empty_candidates"
    lines = (results(tmp_path, "empty") / "pair_ani_audit.tsv").read_text().splitlines()
    assert lines == ["\t".join(pair_ani.AUDIT_FIELDS)]


def test_checkv_anicalc_writes_no_audit_and_no_order_check(tmp_path, stub_path):
    groups, status = finish(tmp_path, "checkv_anicalc", {"L": 180, "S": 100}, [SELF[0], *TOY, SELF[1]], "old")
    assert groups == {"L": {"L", "S"}} and "pair_ani" not in status
    assert not (results(tmp_path, "old") / "pair_ani_audit.tsv").exists()


def aniclust_in_process(fna, ani, out):
    """The vendored aniclust at the catalog's thresholds, run in this process (it prints progress)."""
    argv = [str(ANICLUST), "--fna", str(fna), "--ani", str(ani), "--out", str(out)]
    argv += ["--min_ani", "95", "--min_tcov", "85", "--min_qcov", "0"]
    saved = sys.argv
    sys.argv = argv
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            namespace = runpy.run_path(str(ANICLUST), run_name="__main__")
    finally:
        sys.argv = saved
    namespace["out"].close()  # aniclust leaves its output open; a process exit would flush it


def load_build():
    spec = importlib.util.spec_from_file_location("catalog_order_check", BUILD)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_reversing_all_order_sensitive_pairs_at_once_answers_for_each_pair(tmp_path):
    """The status reports one aniclust rerun with every order-sensitive pair reversed together. On random
    graphs (ties in length included), that rerun changes the clusters exactly when reversing some single
    pair does, and when it does not, no subset of the pairs changes them either."""
    build = load_build()
    rng = random.Random(7)
    passing, failing = (99.0, 100.0, 100.0), (90.0, 100.0, 100.0)
    seen_change = seen_same = 0
    for graph in range(12):
        work = tmp_path / f"g{graph}"
        work.mkdir()
        names = [f"s{i}" for i in range(7)]
        lengths = {name: rng.choice([100, 200, 200, 300, 400]) for name in names}
        fna = work / "all.fna"
        fna.write_text("".join(f">{name}\n{'A' * lengths[name]}\n" for name in names))
        rows = {
            (q, t): passing if rng.random() < 0.3 else failing for q, t in itertools.permutations(names, 2)
        }
        ani = work / "ani.tsv"
        ani.write_text(
            "qname\ttname\tnum_alns\tpid\tqcov\ttcov\n"
            + "".join(f"{q}\t{t}\t1\t{v[0]}\t{v[1]}\t{v[2]}\n" for (q, t), v in rows.items())
        )
        clusters = work / "clusters.tsv"
        aniclust_in_process(fna, ani, clusters)
        chosen = rng.sample(sorted(rows), 4)
        flips = {pair: failing if rows[pair] == passing else passing for pair in chosen}
        counter = itertools.count()

        def check(subset):
            target = work / f"run{next(counter)}"
            target.mkdir()
            return build.order_sensitive_clustering(
                {pair: flips[pair] for pair in subset},
                ani,
                clusters,
                target,
                lambda table, output: aniclust_in_process(fna, table, output),
            )["changes_clustering"]

        together = check(chosen)
        alone = [check([pair]) for pair in chosen]
        assert together == any(alone), graph
        if not together:
            for size in (2, 3):
                assert not any(check(subset) for subset in itertools.combinations(chosen, size)), graph
        seen_change += together
        seen_same += not together
    assert seen_change and seen_same  # both outcomes were exercised


def test_rule_declares_the_audit_as_a_result_only_with_unique_columns(tmp_path):
    from test_viral_dag import run_dag

    def outputs(method, path):
        path.mkdir()
        params = {"ani_method": method, "query_shards": 1}
        result = run_dag(path, {"viral_catalog": {"enabled": True, "parameters": params}}, candidates=True)
        assert result.returncode == 0, result.stdout + result.stderr
        block = result.stdout.split("rule build_viral_catalog:")[1]
        return block.split("\n    output:")[1].split("\n    log:")[0]

    declared = outputs("unique_columns", tmp_path / "a")
    assert "results/viral_catalog/pair_ani_audit.tsv" in declared
    assert "pair_ani_audit.tsv" not in outputs("checkv_anicalc", tmp_path / "b")


def test_methods_text_states_the_gap_rule_and_the_order_sensitivity_check():
    from control.config import load_module_defaults
    from control.methods import paragraph

    settings = load_module_defaults(ROOT)["viral_catalog"]
    text = paragraph("viral_catalog", settings, {})
    assert "gap column" in text and "judged by that base alone" in text  # B4-D4
    assert "order-sensitive" in text and "pair_ani_audit.tsv" in text  # B4-D3
    assert "aniclust was run a second time" in text and "reversed" in text
    assert "only with the shorter sequence as query" in text and "passes_only_in_reverse" in text  # B5-D3
    old = paragraph("viral_catalog", dict(settings, ani_method="checkv_anicalc"), {})
    assert "order-sensitive" not in old and "gap column" not in old


def catalog_status(run, pair_ani):
    path = run / "results/viral_catalog/status.json"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps({"state": "succeeded", "ani_method": "unique_columns", "pair_ani": pair_ani}))


def catalog_paragraph(tmp_path, pair_ani=None):
    from control.methods import write_methods
    from test_methods import fake_run

    run = fake_run(tmp_path)
    if pair_ani is not None:
        catalog_status(run, pair_ani)
    methods, _, _ = write_methods(run, tmp_path / "out", ROOT)
    return next(line for line in methods.read_text().splitlines() if line.startswith("**viral_catalog.**"))


def test_methods_draft_states_this_runs_order_sensitive_pairs(tmp_path):
    base = {"pairs": 40, "order_sensitive_pairs": 2, "order_search": {"fixed_alternatives": 1}}
    changed = {
        "pairs": 2,
        "rerun": True,
        "changes_clustering": True,
        "votus": 12,
        "votus_with_outcomes_reversed": 13,
        "clusters_differing": 1,
        "sequences_moved": 1,
    }
    text = catalog_paragraph(tmp_path / "a", dict(base, order_sensitive_clustering=changed))
    assert (
        "In this run, 2 of 40 sequence pairs were order-sensitive (1 pair with more than five overlapping "
        "HSPs checked with three orders only); reversing their outcomes changed 1 of 12 vOTUs "
        "(1 sequence assigned to another representative)."
    ) in text
    same = dict(changed, changes_clustering=False, clusters_differing=0, sequences_moved=0)
    text = catalog_paragraph(tmp_path / "b", dict(base, order_search={}, order_sensitive_clustering=same))
    assert text.endswith(
        "2 of 40 sequence pairs were order-sensitive; reversing their outcomes left every vOTU unchanged."
    )
    none = dict(base, order_sensitive_pairs=0, order_search={"no_trimmed_columns": 40})
    text = catalog_paragraph(tmp_path / "c", dict(none, order_sensitive_clustering=dict(changed, pairs=0)))
    assert text.endswith("In this run, no order-sensitive pair was found among 40 sequence pairs.")
    # a catalog built before the check (batch 3) has the count but no rerun
    text = catalog_paragraph(tmp_path / "d", base)
    assert "whether they change the vOTUs was not tested for this catalog" in text
    # no catalog result yet: the paragraph states the method only
    assert "In this run" not in catalog_paragraph(tmp_path / "e")


def project(tmp_path, parameters):
    (tmp_path / "samples.tsv").write_text("sample\tviral_candidates\nS1\tcandidates.fna\n")
    (tmp_path / "candidates.fna").write_text(">v1\nACGTACGT\n")
    config = {
        "schema_version": 1,
        "project": {"id": "fixture", "root": str(tmp_path)},
        "assay": "virome",
        "samples": "samples.tsv",
        "run": {"directory": "runs/a"},
        "modules": {"viral_catalog": {"enabled": True, "parameters": parameters}},
    }
    path = tmp_path / "config.yaml"
    path.write_text(yaml.safe_dump(config))
    return path


def test_anicalc_script_under_unique_columns_is_a_warning(tmp_path):
    from control.config import load_context

    def notices(name, parameters):
        (tmp_path / name).mkdir()
        return [n for n in load_context(project(tmp_path / name, parameters), ROOT).notices if "anicalc" in n]

    (warning,) = notices("set", {"anicalc_script": "my_anicalc.py"})
    assert warning.startswith("WARNING:") and "unique_columns" in warning and "ignored" in warning
    assert notices("anicalc", {"anicalc_script": "my_anicalc.py", "ani_method": "checkv_anicalc"}) == []
    assert notices("unset", {}) == []


@pytest.mark.skipif(shutil.which("snakemake") is None, reason="Snakemake controller unavailable")
def test_check_warns_about_an_ignored_anicalc_script_and_does_not_require_it(tmp_path):
    config = project(tmp_path, {"anicalc_script": "absent_anicalc.py", "query_shards": 1})
    result = subprocess.run(
        [sys.executable, str(ROOT / "scripts/pipeline.py"), "check", "--config", str(config)],
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    assert "WARNING: modules.viral_catalog.parameters.anicalc_script is set" in result.stderr
    report = json.loads(result.stdout[: result.stdout.rindex("}") + 1])
    assert report["missing_paths"] == []
    assert not any("absent_anicalc" in path for path in report["input_paths"])


def test_methods_draft_states_this_runs_reverse_only_pairs(tmp_path):
    """Audit V33, decision B5-D3: pairs passing only with the shorter sequence as query stay out of the
    clustering, and the draft says how many there were in this run."""
    base = {"pairs": 40, "order_sensitive_pairs": 0, "order_search": {}}
    text = catalog_paragraph(tmp_path / "a", dict(base, pairs_passing_only_in_reverse=3))
    assert text.endswith(
        "3 sequence pairs met the thresholds only with the shorter sequence as query and did not join a vOTU "
        "through that search."
    )
    text = catalog_paragraph(tmp_path / "b", dict(base, pairs_passing_only_in_reverse=0))
    assert text.endswith("No sequence pair met the thresholds only with the shorter sequence as query.")
    # a catalog built before the audit column: no sentence
    assert "shorter sequence as query and" not in catalog_paragraph(tmp_path / "c", base)
