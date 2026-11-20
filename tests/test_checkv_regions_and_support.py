"""Audit V22 and B4-D2: CheckV viral regions re-checked, unknown contamination, overlap support.

A stand-in ``checkv`` on PATH writes the CheckV 1.1.1 end_to_end layout (``modules/contamination.py``
and ``modules/quality_summary.py`` on the upstream ``master``, whose ``__version__`` is 1.1.1):
``quality_summary.tsv`` with its 14 columns, ``contamination.tsv``, ``viruses.fna`` for sequences without
a host region and ``proviruses.fna`` with one record per viral region, ``PARENT_N START-END/LENGTH``
(1-based, inclusive). Contamination of a provirus is ``round(100 * host_length / length, 2)``,
completeness and the quality class come from the test's table. ``quality.py`` and
``merge_candidates.py`` run as their rules call them.
"""

import csv
import importlib.util
import json
from pathlib import Path
import random
import subprocess
import sys
from types import SimpleNamespace

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "workflow/scripts/catalogs"

FAKE_CHECKV = r"""
import json, os, sys
from pathlib import Path

args = sys.argv[1:]
with open(os.environ["FAKE_CHECKV_CALLS"], "a") as log:
    log.write(json.dumps(args) + "\n")
if args[0] != "end_to_end" or not Path(args[args.index("-d") + 1]).is_dir():
    sys.exit("fake checkv: expected end_to_end with an existing -d database")
spec = json.loads(Path(os.environ["FAKE_CHECKV_SPEC"]).read_text())
source, out = Path(args[1]), Path(args[2])
out.mkdir(parents=True)
records, name = {}, None
for line in source.read_text().splitlines():
    if line.startswith(">"):
        name = line[1:].split()[0]
        records[name] = ""
    elif line.strip():
        records[name] += line.strip()
QUALITY = ["contig_id", "contig_length", "provirus", "proviral_length", "gene_count", "viral_genes",
           "host_genes", "checkv_quality", "miuvig_quality", "completeness", "completeness_method",
           "contamination", "kmer_freq", "warnings"]
CONTAMINATION = ["contig_id", "contig_length", "total_genes", "viral_genes", "host_genes", "provirus",
                 "proviral_length", "host_length", "region_types", "region_lengths", "region_coords_bp",
                 "region_coords_genes", "region_viral_genes", "region_host_genes"]
quality, contamination, viruses, proviruses = [], [], [], []
for name, seq in records.items():
    entry = spec.get(name, {})
    regions = entry.get("regions", [])
    row = {"contig_id": name, "contig_length": len(seq), "gene_count": 10, "viral_genes": 3,
           "host_genes": 0, "checkv_quality": "Low-quality", "miuvig_quality": "Genome-fragment",
           "completeness": 20.0, "completeness_method": "AAI-based (medium-confidence)",
           "kmer_freq": 1.0, "warnings": ""}
    if any(kind == "host" for kind, _, _ in regions):
        viral = [(s, e) for kind, s, e in regions if kind == "viral"]
        host = sum(e - s + 1 for kind, s, e in regions if kind == "host")
        row.update(provirus="Yes", proviral_length=sum(e - s + 1 for s, e in viral),
                   contamination=round(100.0 * host / len(seq), 2))
        for i, (s, e) in enumerate(viral):
            n = entry.get("native_parent_length", len(seq))
            emitted = entry.get("native_sequence", seq[s - 1:e])
            proviruses.append(f">{name}_{i + 1} {s}-{e}/{n}\n{emitted}\n")
        contamination.append([name, len(seq), 10, 3, 1, "Yes", row["proviral_length"], host,
                              ",".join(k for k, _, _ in regions),
                              ",".join(str(e - s + 1) for _, s, e in regions),
                              ",".join(f"{s}-{e}" for _, s, e in regions), "NA", "NA", "NA"])
    else:
        row.update(provirus="No", proviral_length="NA", contamination=0.0)
        viruses.append(f">{name}\n{entry.get('native_sequence', seq)}\n")
        contamination.append([name, len(seq), 10, 3, 0, "No"] + ["NA"] * 8)
    row.update(entry.get("quality", {}))
    quality.append([row[key] for key in QUALITY])
for filename, header, rows in (("quality_summary.tsv", QUALITY, quality),
                               ("contamination.tsv", CONTAMINATION, contamination)):
    with (out / filename).open("w") as handle:
        handle.write("\t".join(header) + "\n")
        for row in rows:
            handle.write("\t".join(map(str, row)) + "\n")
(out / "viruses.fna").write_text("".join(viruses))
(out / "proviruses.fna").write_text("".join(proviruses))
"""


def dna(length, seed):
    generator = random.Random(seed)
    return "".join(generator.choice("ACGT") for _ in range(length))


def write_fasta(path, records):
    path.write_text("".join(f">{name}\n{seq}\n" for name, seq in records))


def read_tsv(path):
    with Path(path).open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def run_quality(tmp_path, candidates, spec, provenance_rows, settings=None, error=None):
    """quality.py as ``assess_viral_quality`` runs it, with the stand-in checkv first on PATH."""
    bins = tmp_path / "bin"
    bins.mkdir(parents=True)
    fake = bins / "checkv"
    fake.write_text(f"#!{sys.executable}\n{FAKE_CHECKV}")
    fake.chmod(0o755)
    (tmp_path / "db").mkdir()
    write_fasta(tmp_path / "candidates.fna", candidates)
    (tmp_path / "spec.json").write_text(json.dumps(spec))
    fields = list(provenance_rows[0])
    with (tmp_path / "sources.tsv").open("w") as handle:
        handle.write("\t".join(fields) + "\n")
        for row in provenance_rows:
            handle.write("\t".join(str(row[field]) for field in fields) + "\n")
    defaults = yaml.safe_load((ROOT / "config/modules/viral_quality.yaml").read_text())
    out = tmp_path / "out"
    command = [
        sys.executable,
        str(SCRIPTS / "quality.py"),
        "--input",
        str(tmp_path / "candidates.fna"),
        "--provenance",
        str(tmp_path / "sources.tsv"),
        "--database",
        str(tmp_path / "db"),
        "--output",
        str(out),
        "--work",
        str(tmp_path / "work"),
        "--log",
        str(tmp_path / "checkv.log"),
        "--threads",
        "2",
        "--settings",
        json.dumps({**defaults, **(settings or {})}),
    ]
    env = {
        "PATH": f"{bins}:/usr/bin:/bin",
        "FAKE_CHECKV_SPEC": str(tmp_path / "spec.json"),
        "FAKE_CHECKV_CALLS": str(tmp_path / "calls.jsonl"),
    }
    result = subprocess.run(command, capture_output=True, text=True, env=env)
    if error is not None:
        assert result.returncode != 0 and error in result.stderr, result.stderr
        assert not (out / "status.json").exists()
        return
    assert result.returncode == 0, result.stdout + result.stderr + (tmp_path / "checkv.log").read_text()
    calls = [json.loads(line) for line in (tmp_path / "calls.jsonl").read_text().splitlines()]
    decisions = {row["contig_id"]: row for row in read_tsv(out / "decisions.tsv")}
    return out, decisions, calls


def fasta_ids(path):
    return [line[1:].split()[0] for line in Path(path).read_text().splitlines() if line.startswith(">")]


def fasta_sequences(path):
    records = {}
    for block in Path(path).read_text().split(">")[1:]:
        lines = block.splitlines()
        records[lines[0].split()[0]] = "".join(lines[1:])
    return records


@pytest.mark.parametrize(
    "entry, diagnostic",
    [
        ({"native_sequence": "CCGTACGT"}, "does not match input sequence parent"),
        (
            {"regions": [["host", 1, 4], ["viral", 5, 8]], "native_sequence": "CCGT"},
            "does not match input sequence parent",
        ),
        (
            {"regions": [["host", 1, 4], ["viral", 5, 8]], "native_parent_length": 9},
            "parent length differs from input sequence parent",
        ),
    ],
)
def test_checkv_native_fasta_is_bound_to_the_input_sequence(tmp_path, entry, diagnostic):
    run_quality(
        tmp_path,
        [("parent", "ACGTACGT")],
        {"parent": entry},
        [{"candidate_id": "parent", "source_tools": "VIBRANT"}],
        error=diagnostic,
    )


def test_single_region_provirus_gets_its_own_second_pass_row(tmp_path):
    """B4-D2: a provirus with one viral region is re-checked like a split one, so its quality row
    describes the region; the parent's row (contamination = the parent's host share) is not used."""
    parent = dna(9000, 1)
    spec = {
        # first pass: 3000 bp host flank, so the parent's row says 33.33 % contamination
        "p1": {
            "regions": [["host", 1, 3000], ["viral", 3001, 9000]],
            "quality": {"checkv_quality": "Medium-quality", "completeness": 61.5, "viral_genes": 7},
        },
        "v1": {"quality": {"checkv_quality": "Low-quality", "completeness": 12.0}},
        # second pass: the region alone, no host flank left
        "p1_1": {"quality": {"checkv_quality": "Medium-quality", "completeness": 64.0, "viral_genes": 8}},
    }
    rows = [
        {"candidate_id": "p1", "source_tools": "VirSorter2"},
        {"candidate_id": "v1", "source_tools": "VIBRANT,DeepVirFinder"},
    ]
    out, decisions, calls = run_quality(tmp_path, [("p1", parent), ("v1", dna(1500, 2))], spec, rows)
    assert len(calls) == 2 and fasta_ids(calls[1][1]) == ["p1_1"]
    assert calls[1][calls[1].index("-d") + 1] == calls[0][calls[0].index("-d") + 1]
    region = decisions["p1_1"]
    assert region["parent_contig_id"] == "p1" and region["coordinates"] == "3001-9000/9000"
    assert (region["region_start"], region["region_end"], region["length"]) == ("3001", "9000", "6000")
    assert region["quality_evidence_scope"] == "region_checkv_rerun"
    assert region["checkv_file"].endswith("/checkv_regions/quality_summary.tsv")
    # quality and contamination come from the second pass, not the parent's 33.33 %
    assert (region["checkv_quality"], region["completeness"], region["viral_genes"]) == (
        "medium-quality",
        "64.0",
        "8",
    )
    assert region["contamination"] == "0.0" and region["contamination_known"] == "true"
    assert region["proviral_in_rerun"] == "false"
    # selection changes with it: the parent's 33.33 % would exceed genome_max_contamination (10)
    assert region["genome_quality_decision"] == "keep"
    assert fasta_ids(out / "genome_quality.fna") == ["p1_1"]
    assert fasta_sequences(out / "community.fna")["p1_1"] == parent[3000:9000]
    regions = {row["contig_id"]: row for row in read_tsv(out / "region_quality_summary.tsv")}
    assert set(regions) == {"p1_1"} and regions["p1_1"]["provirus"] == "No"
    # the first-pass CheckV outputs are copied unchanged (the parent's row stays in quality_summary.tsv)
    first = {row["contig_id"]: row for row in read_tsv(out / "quality_summary.tsv")}
    assert first["p1"]["contamination"] == "33.33"
    assert (out / "proviruses.fna").read_text().startswith(">p1_1 3001-9000/9000\n")
    status = json.loads((out / "status.json").read_text())
    assert (status["region_parents"], status["multi_region_parents"], status["region_records"]) == (1, 0, 1)
    assert status["regions_proviral_in_rerun"] == 0


def test_whole_contig_virus_keeps_its_first_pass_row(tmp_path):
    """Guard (B4-D2): a sequence without host region is not re-checked; its row is the first pass's."""
    spec = {"v1": {"quality": {"checkv_quality": "High-quality", "completeness": 91.0, "contamination": 1.5}}}
    rows = [{"candidate_id": "v1", "source_tools": "VIBRANT,DeepVirFinder"}]
    out, decisions, calls = run_quality(tmp_path, [("v1", dna(6000, 13))], spec, rows)
    assert len(calls) == 1
    whole = decisions["v1"]
    assert whole["parent_contig_id"] == "v1" and whole["coordinates"] == ""
    assert (whole["region_start"], whole["region_end"]) == ("1", "6000")
    assert whole["quality_evidence_scope"] == "contig" and whole["multi_tool"] == "true"
    assert whole["checkv_file"].endswith("/checkv/quality_summary.tsv")
    assert (whole["checkv_quality"], whole["completeness"], whole["contamination"]) == (
        "high-quality",
        "91.0",
        "1.5",
    )
    assert whole["community_decision"] == whole["genome_quality_decision"] == "keep"
    assert whole["proviral_in_rerun"] == "NA"


def test_region_the_second_pass_still_calls_proviral_is_flagged_not_cut_again(tmp_path):
    """B4-D16 item 5: the second pass finds a host flank in a single region; the region stays as the
    first pass cut it, is flagged in ``proviral_in_rerun`` and gets no third CheckV pass."""
    parent = dna(3000, 14)
    spec = {
        "p3": {"regions": [["host", 1, 200], ["viral", 201, 3000]]},
        "p3_1": {"regions": [["host", 1, 100], ["viral", 101, 2800]]},
    }
    rows = [{"candidate_id": "p3", "source_tools": "VirSorter2"}]
    out, decisions, calls = run_quality(tmp_path, [("p3", parent)], spec, rows)
    assert len(calls) == 2
    region = decisions["p3_1"]
    assert region["proviral_in_rerun"] == "true" and region["quality_evidence_scope"] == "region_checkv_rerun"
    # the second pass's contamination (100 of 2800 bp) is the region's row
    assert region["contamination"] == "3.57" and region["length"] == "2800"
    assert fasta_ids(out / "community.fna") == ["p3_1"]
    assert fasta_sequences(out / "community.fna")["p3_1"] == parent[200:3000]
    status = json.loads((out / "status.json").read_text())
    assert status["regions_proviral_in_rerun"] == 1 and status["region_records"] == 1


def test_two_regions_of_one_parent_each_get_their_own_checkv_row(tmp_path):
    parent = dna(7800, 3)
    spec = {
        "p2": {
            "regions": [
                ["host", 1, 100],
                ["viral", 101, 1600],
                ["host", 1601, 1700],
                ["viral", 1701, 7700],
                ["host", 7701, 7800],
            ],
            "quality": {"checkv_quality": "Medium-quality", "completeness": 70.0},
        },
        "p1": {"regions": [["viral", 1, 2000], ["host", 2001, 2400]]},
        "v1": {},
        # second pass: the regions as CheckV cut them; p2_1 still carries a 50 bp host flank
        "p2_1": {
            "regions": [["host", 1, 50], ["viral", 51, 1500]],
            "quality": {"checkv_quality": "Low-quality", "completeness": 21.0, "viral_genes": 2},
        },
        "p2_2": {"quality": {"checkv_quality": "High-quality", "completeness": 96.0, "viral_genes": 14}},
    }
    rows = [
        {"candidate_id": "p2", "source_tools": "VirSorter2", "overlap_tool_count": 2},
        {"candidate_id": "p1", "source_tools": "VIBRANT", "overlap_tool_count": 1},
        {"candidate_id": "v1", "source_tools": "DeepVirFinder", "overlap_tool_count": 1},
    ]
    candidates = [("p2", parent), ("p1", dna(2400, 4)), ("v1", dna(1200, 5))]
    out, decisions, calls = run_quality(tmp_path, candidates, spec, rows)

    # the first pass sees the candidates, the second only the regions (since B4-D2 also p1's single
    # region), with the same database
    assert len(calls) == 2
    assert calls[1][calls[1].index("-d") + 1] == calls[0][calls[0].index("-d") + 1] == str(tmp_path / "db")
    assert fasta_ids(calls[1][1]) == ["p2_1", "p2_2", "p1_1"]
    regions = {row["contig_id"]: row for row in read_tsv(out / "region_quality_summary.tsv")}
    assert set(regions) == {"p2_1", "p2_2", "p1_1"} and regions["p2_1"]["contamination"] == "3.33"

    first, second = decisions["p2_1"], decisions["p2_2"]
    for row, start, end in ((first, 101, 1600), (second, 1701, 7700)):
        assert row["parent_contig_id"] == "p2" and row["quality_evidence_scope"] == "region_checkv_rerun"
        assert (row["region_start"], row["region_end"]) == (str(start), str(end))
        assert row["coordinates"] == f"{start}-{end}/7800" and row["length"] == str(end - start + 1)
        assert row["checkv_file"].endswith("/checkv_regions/quality_summary.tsv")
        assert row["source_tools"] == "VirSorter2" and row["multi_tool"] == "false"
        assert (row["exact_tool_count"], row["overlap_tool_count"]) == ("1", "2")
    # each region is selected on its own CheckV row, not the parent's (Medium-quality, 3.85 %)
    assert (first["checkv_quality"], first["completeness"], first["contamination"]) == (
        "low-quality",
        "21.0",
        "3.33",
    )
    assert (second["checkv_quality"], second["completeness"], second["contamination"]) == (
        "high-quality",
        "96.0",
        "0.0",
    )
    assert first["genome_quality_decision"] == "exclude" and second["genome_quality_decision"] == "keep"
    assert (first["proviral_in_rerun"], second["proviral_in_rerun"]) == ("true", "false")
    assert fasta_ids(out / "genome_quality.fna") == ["p2_2"]
    assert sorted(fasta_ids(out / "community.fna")) == ["p1_1", "p2_1", "p2_2", "v1"]
    # the kept region is CheckV's first-pass cut, also where the second pass trims further
    assert fasta_sequences(out / "community.fna")["p2_1"] == parent[100:1600]

    # the single region reads its own second-pass row; the whole sequence its first-pass row
    assert decisions["p1_1"]["quality_evidence_scope"] == "region_checkv_rerun"
    assert (decisions["p1_1"]["region_start"], decisions["p1_1"]["region_end"]) == ("1", "2000")
    assert decisions["v1"]["quality_evidence_scope"] == "contig"
    assert (decisions["v1"]["region_start"], decisions["v1"]["region_end"]) == ("1", "1200")
    status = json.loads((out / "status.json").read_text())
    assert status["multi_region_parents"] == 1 and status["region_parents"] == 2
    assert status["region_records"] == 3 and status["regions_proviral_in_rerun"] == 1
    assert status["region_native_output"].endswith("/checkv_regions")


def test_without_regions_the_region_table_is_header_only(tmp_path):
    out, decisions, calls = run_quality(
        tmp_path, [("v1", dna(1500, 6))], {"v1": {}}, [{"candidate_id": "v1", "source_tools": "VIBRANT"}]
    )
    assert len(calls) == 1
    lines = (out / "region_quality_summary.tsv").read_text().splitlines()
    assert lines[0].split("\t")[:3] == ["contig_id", "contig_length", "provirus"] and len(lines) == 1
    status = json.loads((out / "status.json").read_text())
    assert status["region_parents"] == status["multi_region_parents"] == 0
    assert status["region_native_output"] is None
    # provenance without viral_detection's overlap column (older or imported tables)
    assert decisions["v1"]["exact_tool_count"] == "1" and decisions["v1"]["overlap_tool_count"] == "NA"


def test_unknown_contamination_passes_as_before_and_is_stated(tmp_path):
    spec = {"v_na": {"quality": {"contamination": "NA"}}, "v_known": {"quality": {"contamination": 0.0}}}
    rows = [
        {"candidate_id": "v_na", "source_tools": "VIBRANT"},
        {"candidate_id": "v_known", "source_tools": "VIBRANT"},
    ]
    candidates = [("v_na", dna(1500, 7)), ("v_known", dna(1500, 8))]
    out, decisions, _ = run_quality(tmp_path, candidates, spec, rows)
    unknown, known = decisions["v_na"], decisions["v_known"]
    assert unknown["contamination"] == "NA" and unknown["contamination_known"] == "false"
    assert known["contamination"] == "0.0" and known["contamination_known"] == "true"
    assert unknown["community_decision"] == known["community_decision"] == "keep"
    status = json.loads((out / "status.json").read_text())
    assert status["contamination_unknown"] == 1 and status["contamination_unknown_in_community"] == 1
    # still read as 0 by the thresholds: a 0 % ceiling keeps the unknown row (selection unchanged)
    out, decisions, _ = run_quality(
        tmp_path / "strict", candidates, spec, rows, {"community_max_contamination": 0}
    )
    assert decisions["v_na"]["community_decision"] == "keep"


def run_merge(tmp_path, assembly, callers, dvf_rows):
    write_fasta(tmp_path / "contigs.fna", assembly)
    command = [sys.executable, str(SCRIPTS / "merge_candidates.py")]
    for flag, records in callers.items():
        write_fasta(tmp_path / f"{flag}.fna", records)
        command += [f"--{flag}", str(tmp_path / f"{flag}.fna")]
    if dvf_rows:
        (tmp_path / "dvf.tsv").write_text(
            "name\tlen\tscore\tpvalue\n" + "".join("\t".join(map(str, r)) + "\n" for r in dvf_rows)
        )
        command += ["--dvf-predictions", str(tmp_path / "dvf.tsv")]
    command += [
        "--assembly",
        str(tmp_path / "contigs.fna"),
        "--output-fasta",
        str(tmp_path / "candidates.fna"),
        "--provenance",
        str(tmp_path / "sources.tsv"),
        "--status",
        str(tmp_path / "status.json"),
    ]
    result = subprocess.run(command, capture_output=True, text=True)
    assert result.returncode == 0, result.stdout + result.stderr
    rows = read_tsv(tmp_path / "sources.tsv")
    return {row["source_ids"]: row for row in rows}, json.loads((tmp_path / "status.json").read_text())


def test_trimmed_region_and_whole_contig_call_share_overlap_support(tmp_path):
    c1, c2 = dna(3000, 9), dna(2500, 10)
    rows, status = run_merge(
        tmp_path,
        [("c1", c1), ("c2", c2)],
        {"vibrant": [("c2_fragment_1", c2[200:2200])], "virsorter2": [("c1||full", c1[100:2900])]},
        [("c1", 3000, 0.95, 0.01), ("c2", 2500, 0.2, 0.4)],
    )
    whole, trimmed, fragment = (
        rows["DeepVirFinder:c1"],
        rows["VirSorter2:c1||full"],
        rows["VIBRANT:c2_fragment_1"],
    )
    # exact-sequence support (what the selection reads) stays one tool each
    assert [r["source_tools"] for r in (whole, trimmed, fragment)] == [
        "DeepVirFinder",
        "VirSorter2",
        "VIBRANT",
    ]
    assert [r["exact_tool_count"] for r in (whole, trimmed, fragment)] == ["1", "1", "1"]
    # overlap on the parent contig: the whole-contig call and the trimmed region share support
    assert (whole["overlap_tool_count"], trimmed["overlap_tool_count"]) == ("2", "2")
    assert whole["overlap_tools"] == trimmed["overlap_tools"] == "VirSorter2,DeepVirFinder"
    assert (fragment["overlap_tool_count"], fragment["overlap_tools"]) == ("1", "VIBRANT")
    # identity on the parent: 1-based, inclusive
    assert (whole["parent_id"], whole["region_start"], whole["region_end"]) == ("c1", "1", "3000")
    assert (trimmed["parent_id"], trimmed["region_start"], trimmed["region_end"]) == ("c1", "101", "2900")
    assert (fragment["parent_id"], fragment["region_start"], fragment["region_end"]) == ("c2", "201", "2200")
    assert status["call_locations"]["located"] == 3
    assert status["candidates_with_more_overlap_than_exact_support"] == 2


def test_a_call_that_cannot_be_placed_has_no_overlap_count(tmp_path):
    c1 = dna(3000, 11)
    rows, status = run_merge(
        tmp_path,
        [("c1", c1)],
        {"virsorter2": [("renamed||full", c1[:2000]), ("c1||full", dna(2000, 12))]},
        [],
    )
    for row in rows.values():
        assert row["overlap_tool_count"] == row["parent_id"] == row["region_start"] == "NA"
        assert row["exact_tool_count"] == "1"
    assert status["call_locations"]["parent_not_in_assembly"] == 1
    assert status["call_locations"]["sequence_not_in_parent"] == 1
    assert status["candidates_without_location"] == 2


def test_tool_count_does_not_change_selection_at_default_min_viral_genes():
    """Guard for the claim in CHANGELOG V22: with ``min_viral_genes: 0`` the viral-evidence test is
    always met (``viral_genes >= 0``; NA reads 0), so one or several tools give the same tiers."""
    spec = importlib.util.spec_from_file_location("v22_policy", SCRIPTS / "checkv_policy.py")
    policy = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(policy)
    defaults = SimpleNamespace(**yaml.safe_load((ROOT / "config/modules/viral_quality.yaml").read_text()))
    assert defaults.min_viral_genes == 0
    for row in (
        {"checkv_quality": "Not-determined", "contamination": "NA", "viral_genes": "NA", "host_genes": "NA"},
        {"checkv_quality": "Low-quality", "contamination": "0", "viral_genes": "0", "host_genes": "3"},
        {"checkv_quality": "High-quality", "contamination": "2", "viral_genes": "9", "host_genes": "0"},
    ):
        for length in (999, 1000, 6000):
            single = policy.classify("A" * length, row, "VIBRANT", defaults)
            several = policy.classify("A" * length, row, "VIBRANT,VirSorter2", defaults)
            assert single[:2] == several[:2] and single[-1] == several[-1]


def test_caller_threshold_counts_distinct_names_without_changing_the_merge():
    spec = importlib.util.spec_from_file_location("caller_evidence_policy", SCRIPTS / "checkv_policy.py")
    policy = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(policy)
    defaults = SimpleNamespace(**yaml.safe_load((ROOT / "config/modules/viral_quality.yaml").read_text()))
    defaults.min_viral_genes = 1
    row = {"checkv_quality": "Low-quality", "contamination": "0", "viral_genes": "0"}
    sequence = "A" * 2000
    assert not policy.classify(sequence, row, "VIBRANT,vibrant", defaults)[0]
    assert policy.classify(sequence, row, "VIBRANT,VirSorter2", defaults)[0]
    defaults.community_min_exact_callers = 1
    assert not policy.classify(sequence, row, "external", defaults)[0]
    assert policy.classify(sequence, row, "VIBRANT", defaults)[0]
    defaults.community_min_exact_callers = 3
    assert not policy.classify(sequence, row, "VIBRANT,VirSorter2", defaults)[0]
    defaults.community_min_exact_callers = 0
    assert not policy.classify(sequence, row, "VIBRANT,VirSorter2,geNomad", defaults)[0]
