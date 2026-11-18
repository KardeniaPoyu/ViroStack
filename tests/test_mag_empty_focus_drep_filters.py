"""Audit V17: an empty focus sample and dRep's own quality filter are results, not failures.

* ``mag_collection`` (candidates mode) stopped the whole pool when one focus run had no DAS Tool
  bin. Such a run is pooled as nothing and named in the provenance; when no focus run has a bin the
  pool is empty with the state ``no_candidates`` and the MAG chain ends in its stated empty results.
* The dRep membership check accepted only selected MAGs under 50 kb (dRep's ``-l``) as missing from
  dRep's clustering. dRep also drops genomes by ``-comp``/``-con``, which can be stricter than the
  selection (``mag_catalog.dereplication``); such a MAG is ``dRep_filtered`` with its reason. A MAG
  that no dRep filter explains still stops the step.

The dRep fixtures follow dRep 3.7.1 (the pinned version, ``drep/d_filter.py``): with
``--genomeInfo`` it writes ``data_tables/genomeInfo.csv`` holding every row of that file plus
``length``/``N50`` for the genomes that passed ``-l``; ``Cdb.csv``/``Wdb.csv`` list only genomes
that passed all filters. No real dRep is run here.
"""

import csv
import importlib.util
import json
from pathlib import Path
import sys

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts/mag"))


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, ROOT / path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


mag = load("mag_operations_v17", "workflow/scripts/mag/operations.py")
collection = load("mag_collection_v17", "workflow/scripts/mag/collection.py")
promotion = load("mag_promotion_v17", "workflow/scripts/mag/promotion.py")


def write_table(path, fields, records, delimiter="\t"):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter=delimiter)
        writer.writeheader()
        writer.writerows(records)


def rows(path):
    with Path(path).open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def parameters(**overrides):
    merged = {}
    for name in ("mag_binning", "mag_quality", "mag_catalog", "mag_abundance", "mag_annotation"):
        merged.update(yaml.safe_load((ROOT / "config/modules" / f"{name}.yaml").read_text()))
    merged.update(id_prefix="example", min_contig_bp=4, **overrides)
    return merged


def pipeline(tmp_path, **extra):
    cfg = {"parameters": parameters(), "samples": ["a"], "assemblies": {}, "reads": {}}
    cfg.update(extra)
    return mag.Pipeline(cfg, tmp_path, 1)


def no_tools(*args, **kwargs):
    raise AssertionError("no tool may run on an empty pool")


# --- (a) a focus sample with no DAS Tool bin ------------------------------------------------------


def empty_focus_run(root):
    """A focus run whose three binners and DAS Tool kept nothing, written by mag_binning's own code."""
    run = pipeline(root)
    run.run = lambda *args, **kwargs: None
    for method in ("metabat2", "concoct", "maxbin2"):
        out = root / "binning" / method
        out.mkdir(parents=True)
        run.binning(out, method)
    run.run = no_tools
    out = root / "dastool"
    out.mkdir()
    run.dastool(out)
    assert json.loads((out / "status.json").read_text())["status"] == "no_candidates"
    return out / "bins", out / "contig_to_bin.tsv"


def focus_with_bins(root, genomes):
    root.mkdir(parents=True)
    members = []
    for name, contig in genomes.items():
        (root / "bins").mkdir(exist_ok=True)
        (root / "bins" / f"{name}.fa").write_text(f">{contig}\nACGT\n")
        members.append({"contig_id": contig, "mag_id": name, "dastool_bin": "native_" + name})
    write_table(root / "contig_to_bin.tsv", ["contig_id", "mag_id", "dastool_bin"], members)
    return root / "bins", root / "contig_to_bin.tsv"


def manifest(root, focus):
    path = root / "settings/collection.tsv"
    write_table(
        path,
        ["focus_sample", "genomes_dir", "contig_map"],
        [{"focus_sample": s, "genomes_dir": str(g), "contig_map": str(m)} for s, (g, m) in focus.items()],
    )
    return path


def collect(root, path):
    out = root / "pool"
    collection.collect_candidates(
        path,
        root,
        out / "genomes",
        out / "source_mapping.tsv",
        out / "candidate_contig_to_bin.tsv",
        out / "provenance.json",
    )
    return out


def test_focus_sample_without_bins_is_reported_and_the_others_are_pooled(tmp_path):
    focus = {
        "focus_a": focus_with_bins(tmp_path / "focus_a", {"a1": "ca1", "a2": "ca2"}),
        "focus_b": empty_focus_run(tmp_path / "focus_b"),
    }
    out = collect(tmp_path, manifest(tmp_path, focus))
    assert sorted(p.name for p in (out / "genomes").iterdir()) == ["a1.fa", "a2.fa"]
    assert {r["source_sample"] for r in rows(out / "source_mapping.tsv")} == {"focus_a"}
    assert len(rows(out / "candidate_contig_to_bin.tsv")) == 2
    provenance = json.loads((out / "provenance.json").read_text())
    assert provenance["status"] == "completed" and provenance["candidates"] == 2
    assert provenance["focus_samples_without_candidates"] == ["focus_b"]
    assert [(i["focus_sample"], i["candidates"]) for i in provenance["focus_inputs"]] == [
        ("focus_a", 2),
        ("focus_b", 0),
    ]


def test_no_focus_sample_with_bins_ends_in_stated_empty_results(tmp_path):
    focus = {s: empty_focus_run(tmp_path / s) for s in ("focus_a", "focus_b")}
    out = collect(tmp_path, manifest(tmp_path, focus))
    provenance = json.loads((out / "provenance.json").read_text())
    assert provenance["status"] == "no_candidates" and provenance["candidates"] == 0
    assert provenance["focus_samples_without_candidates"] == ["focus_a", "focus_b"]
    assert list((out / "genomes").iterdir()) == []
    assert rows(out / "source_mapping.tsv") == [] and rows(out / "candidate_contig_to_bin.tsv") == []

    # The empty pool runs through quality, dereplication and promotion as the rules call them
    # (mag_quality.source: collection), each ending in its own empty state; no tool is started.
    work = tmp_path / "work"
    run = pipeline(
        work,
        candidates_genomes=str(out / "genomes"),
        selected_genomes=str(work / "select/bins"),
        genome_info=str(work / "genomeInfo.csv"),
    )
    run.run = no_tools
    for name in ("checkm2", "gunc", "select"):
        (work / name).mkdir(parents=True)
        getattr(run, name)(work / name)
    mag.genome_info(work / "select/bins", work / "select/mag_quality.tsv", work / "genomeInfo.csv")
    (work / "drep").mkdir()
    run.drep(work / "drep")
    assert json.loads((work / "select/status.json").read_text())["status"] == "no_candidates"
    assert json.loads((work / "drep/status.json").read_text())["status"] == "no_qualifying_genomes"
    promotion.promote(
        out / "source_mapping.tsv",
        out / "candidate_contig_to_bin.tsv",
        work / "select/mag_quality.tsv",
        work / "drep/candidate_to_representative.tsv",
        tmp_path / "all.tsv",
        tmp_path / "all_contigs.tsv",
        tmp_path / "promotion.json",
        tmp_path / "candidate_quality.tsv",
        tmp_path / "mag_quality.tsv",
        tmp_path / "contig_to_bin.tsv",
    )
    for name in ("all.tsv", "all_contigs.tsv", "mag_quality.tsv", "contig_to_bin.tsv"):
        assert rows(tmp_path / name) == []


# --- (b) dRep's own filters ------------------------------------------------------------------------

LONG = 60000  # above dRep's -l 50000: only a quality filter can remove it


def genome(directory, name, length):
    directory.mkdir(parents=True, exist_ok=True)
    (directory / f"{name}.fa").write_text(f">{name}_contig\n" + "ACGT" * (length // 4) + "\n")


def drep_case(tmp_path, quality, clustered, dereplication=None, genome_info_rows=...):
    """Selected genomes with their quality; a fake dRep writes 3.7.1-shaped tables.

    quality: name -> (length, completeness, contamination); clustered: names dRep kept.
    genome_info_rows: names dRep records in genomeInfo.csv (default: all, as with --genomeInfo);
    None as a whole means dRep wrote no genomeInfo.csv.
    """
    selected = tmp_path / "selected"
    for name, (length, _, _) in quality.items():
        genome(selected, name, length)
    info = tmp_path / "genomeInfo.csv"
    write_table(
        info,
        ["genome", "completeness", "contamination"],
        [{"genome": f"{n}.fa", "completeness": c, "contamination": x} for n, (_, c, x) in quality.items()],
        ",",
    )
    extra = {"dereplication": dereplication} if dereplication else {}
    run = mag.Pipeline(
        {
            "parameters": parameters(**extra),
            "samples": ["a"],
            "assemblies": {},
            "reads": {},
            "selected_genomes": str(selected),
            "genome_info": str(info),
        },
        tmp_path,
        1,
    )
    calls = []
    recorded = list(quality) if genome_info_rows is ... else genome_info_rows

    def fake_drep(env, argv, stdout=None, **kwargs):
        argv = [str(a) for a in argv]
        calls.append(argv)
        out = Path(argv[2])
        minimum = int(argv[argv.index("-l") + 1])
        if recorded is not None:
            write_table(
                out / "data_tables/genomeInfo.csv",
                ["genome", "completeness", "contamination", "length", "N50"],
                [
                    {
                        "genome": f"{n}.fa",
                        "completeness": float(quality[n][1]),
                        "contamination": float(quality[n][2]),
                        # dRep 3.7.1 adds length/N50 only for genomes that passed -l.
                        "length": quality[n][0] if quality[n][0] >= minimum else "",
                        "N50": quality[n][0] if quality[n][0] >= minimum else "",
                    }
                    for n in recorded
                ],
                ",",
            )
        winner = clustered[0]
        write_table(
            out / "data_tables/Cdb.csv",
            ["genome", "secondary_cluster", "primary_cluster"],
            [{"genome": f"{n}.fa", "secondary_cluster": "1_1", "primary_cluster": "1"} for n in clustered],
            ",",
        )
        write_table(
            out / "data_tables/Wdb.csv",
            ["genome", "cluster", "score"],
            [{"genome": f"{winner}.fa", "cluster": "1_1", "score": "1"}],
            ",",
        )
        (out / "dereplicated_genomes").mkdir(parents=True)
        (out / "dereplicated_genomes" / f"{winner}.fa").write_bytes((selected / f"{winner}.fa").read_bytes())

    run.run = fake_drep
    out = tmp_path / "drep"
    out.mkdir()
    return run, out, calls


def test_drep_quality_removal_of_a_60kb_mag_is_accepted_with_its_reason(tmp_path):
    quality = {
        "rep": (LONG, 95, 2),
        "member": (LONG, 90, 1),
        "low_completeness": (LONG, 60, 2),
        "high_contamination": (LONG, 95, 8),
        "both": (LONG, 60, 8),
        "short": (4000, 95, 2),
    }
    run, out, calls = drep_case(
        tmp_path,
        quality,
        ["rep", "member"],
        dereplication={"min_completeness": 75, "max_contamination": 5},
    )
    run.drep(out)
    argv = calls[0]
    assert [argv[argv.index(f) + 1] for f in ("-l", "-comp", "-con")] == ["50000", "75", "5"]
    table = {r["candidate_id"]: r for r in rows(out / "candidate_to_representative.tsv")}
    assert {n: (r["status"], r["filter_reason"]) for n, r in table.items()} == {
        "rep": ("representative", ""),
        "member": ("member", ""),
        "low_completeness": ("dRep_filtered", "completeness"),
        "high_contamination": ("dRep_filtered", "contamination"),
        "both": ("dRep_filtered", "completeness;contamination"),
        "short": ("dRep_filtered", "length"),
    }
    status = json.loads((out / "status.json").read_text())
    assert status["status"] == "completed" and status["genomes"] == 1
    assert status["filters"] == {"min_length": 50000, "min_completeness": 75, "max_contamination": 5}
    assert status["filtered"] == {
        "completeness": 1,
        "completeness;contamination": 1,
        "contamination": 1,
        "length": 1,
    }


def test_promotion_keeps_a_quality_filtered_mag_as_drep_filtered(tmp_path):
    run, out, _ = drep_case(
        tmp_path, {"rep": (LONG, 95, 2), "low": (LONG, 60, 2)}, ["rep"], {"min_completeness": 75}
    )
    run.drep(out)
    write_table(
        tmp_path / "sources.tsv",
        ["source_sample", "original_mag_id", "new_mag_id", "sequence_sha256"],
        [
            {"source_sample": "f", "original_mag_id": n, "new_mag_id": n, "sequence_sha256": ""}
            for n in ("rep", "low")
        ],
    )
    write_table(
        tmp_path / "contigs.tsv",
        ["contig_id", "mag_id", "dastool_bin", "source_sample"],
        [
            {"contig_id": f"{n}_contig", "mag_id": n, "dastool_bin": n, "source_sample": "f"}
            for n in ("rep", "low")
        ],
    )
    write_table(
        tmp_path / "quality.tsv",
        ["mag_id", "selected"],
        [{"mag_id": n, "selected": "True"} for n in ("rep", "low")],
    )
    promotion.promote(
        tmp_path / "sources.tsv",
        tmp_path / "contigs.tsv",
        tmp_path / "quality.tsv",
        out / "candidate_to_representative.tsv",
        tmp_path / "all.tsv",
        tmp_path / "all_contigs.tsv",
    )
    assert {r["candidate_mag_id"]: r["status"] for r in rows(tmp_path / "all.tsv")} == {
        "low": "dRep_filtered",
        "rep": "representative",
    }


@pytest.mark.parametrize(
    "case",
    [
        # passes every filter dRep was given, yet is absent from its clustering
        dict(quality={"rep": (LONG, 95, 2), "lost": (LONG, 95, 2)}, dereplication={"min_completeness": 75}),
        # would fail -comp 75, but dRep recorded no quality for it
        dict(
            quality={"rep": (LONG, 95, 2), "lost": (LONG, 60, 2)},
            dereplication={"min_completeness": 75},
            genome_info_rows=["rep"],
        ),
        # no genomeInfo.csv at all
        dict(
            quality={"rep": (LONG, 95, 2), "lost": (LONG, 60, 2)},
            dereplication={"min_completeness": 75},
            genome_info_rows=None,
        ),
        # -con 0: dRep 3.7.1 skips a zero threshold (`if max_con != False`), so it removes nothing
        dict(quality={"rep": (LONG, 95, 0), "lost": (LONG, 95, 3)}, dereplication={"max_contamination": 0}),
    ],
    ids=["passes_all_filters", "not_in_genome_info", "no_genome_info", "zero_threshold_is_skipped"],
)
def test_mag_vanishing_without_a_recorded_drep_reason_is_rejected(tmp_path, case):
    run, out, _ = drep_case(
        tmp_path,
        case["quality"],
        ["rep"],
        case["dereplication"],
        case.get("genome_info_rows", ...),
    )
    with pytest.raises(ValueError, match="Unexplained selected genome missing from dRep membership: lost.fa"):
        run.drep(out)
    assert not (out / "status.json").exists()
