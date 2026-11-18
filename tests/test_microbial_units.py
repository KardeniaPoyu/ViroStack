"""Microbial profile units and denominators, checked on two samples from the reporting side (audit V26).

Kraken2 runs with --paired, so its counts are read pairs and its percent uses all fragments (pairs)
of a sample; HUMAnN joined tables keep RPK values and stratified rows. Reports and joined tables are
written by hand in the tools' formats; Kraken2 and HUMAnN are not run.
"""

import csv
import importlib.util
import json
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


def load(name, relative):
    spec = importlib.util.spec_from_file_location(name, ROOT / relative)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


kraken = load("kraken_summary_v26", "workflow/scripts/microbial/kraken_summary.py")
merge = load("profile_merge_v26", "workflow/scripts/microbial/profile_merge.py")


def read(path):
    with Path(path).open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def report(path, rows):
    path.write_text("".join(f"{p:.2f}\t{c}\t{d}\t{r}\t{t}\t{n}\n" for p, c, d, r, t, n in rows))
    return path


def kraken_rows(total, unclassified, species):
    """A paired-mode report: percent = 100 x clade / all fragments (pairs) of the sample."""
    classified = total - unclassified
    rows = (
        [(100 * unclassified / total, unclassified, unclassified, "U", 0, "unclassified")]
        if unclassified
        else []
    )
    rows += [
        (100 * classified / total, classified, 0, "R", 1, "root"),
        (100 * classified / total, classified, 0, "D", 2, "  Bacteria"),
        (100 * sum(species.values()) / total, sum(species.values()), 0, "G", 3, "    Bacillus"),
    ]
    rows += [
        (100 * count / total, count, count, "S", 10 + i, f"      {name}")
        for i, (name, count) in enumerate(species.items())
    ]
    return rows


def test_kraken_counts_and_denominator_are_read_pairs(tmp_path):
    a = report(tmp_path / "A.report", kraken_rows(1000, 100, {"Bacillus x": 600, "Bacillus y": 200}))
    b = report(tmp_path / "B.report", kraken_rows(500, 0, {"Bacillus x": 50, "Bacillus y": 400}))
    merged, taxa, totals = tmp_path / "merged.tsv", tmp_path / "taxa.tsv", tmp_path / "totals.tsv"
    kraken.summarize(["A", "B"], [a, b], "S", merged, taxa, totals, "read_pairs")
    sums = {row["sample_id"]: row for row in read(totals)}
    assert {
        key: sums["A"][key] for key in ("count_unit", "total_fragments", "unclassified", "classified")
    } == {
        "count_unit": "read_pairs",
        "total_fragments": "1000",
        "unclassified": "100",
        "classified": "900",
    }
    assert (sums["B"]["total_fragments"], sums["B"]["unclassified"]) == ("500", "0")
    assert (sums["A"]["rank_clade_total"], sums["A"]["below_rank_or_unassigned"]) == ("800", "200")
    assert all(row["count_unit"] == "read_pairs" for row in read(merged))
    # Proportions from the taxonomy table over the pair totals reproduce Kraken2's own percent column.
    percent = {
        (r["sample_id"], r["taxon_name"]): float(r["percent"]) for r in read(merged) if r["rank_code"] == "S"
    }
    for row in read(taxa):
        name = row["taxonomy"].rsplit("|s__", 1)[1]
        for sample in ("A", "B"):
            share = 100 * int(row[sample]) / int(sums[sample]["total_fragments"])
            assert share == pytest.approx(percent[sample, name], abs=0.005)


def test_kraken_rule_passes_the_unit_of_its_paired_mode():
    rules = (ROOT / "modules/microbial_profiles/rules.smk").read_text()
    assert "--paired --report" in rules and "--count-unit read_pairs" in rules
    assert 'CTX.result("microbial_profiles", "kraken2", "kraken2_sample_totals.tsv")' in rules


def test_rank_clades_beyond_the_root_are_refused(tmp_path):
    broken = report(
        tmp_path / "x.report",
        [(100, 10, 0, "R", 1, "root"), (100, 12, 12, "S", 5, "  too many")],
    )
    with pytest.raises(ValueError, match="exceed the root clade"):
        kraken.summarize(["x"], [broken], "S", tmp_path / "m", tmp_path / "t", tmp_path / "s", "read_pairs")


JOINED = {
    "genefamilies": (
        "# Gene Family\tA_Abundance-RPKs\tB_Abundance-RPKs\n"
        "UNMAPPED\t50\t20\n"
        "UniRef90_X\t30\t10\n"
        "UniRef90_X|g__Bacillus.s__Bacillus_x\t20\t10\n"
        "UniRef90_X|unclassified\t10\t0\n"
        "UniRef90_Y\t20\t70\n"
        "UniRef90_Y|g__Bacillus.s__Bacillus_y\t20\t70\n"
    ),
    "pathabundance": "# Pathway\tA_Abundance\tB_Abundance\nPWY-1\t5\t2\nPWY-1|g__Bacillus.s__Bacillus_x\t5\t2\n",
    "pathcoverage": "# Pathway\tA_Coverage\tB_Coverage\nPWY-1\t0.8\t0.4\nPWY-1|g__Bacillus.s__Bacillus_x\t0.8\t0.4\n",
}


def test_humann_joined_tables_keep_rpk_and_strata_and_say_so(tmp_path, monkeypatch):
    headers = {
        "genefamilies": ("# Gene Family", "_Abundance-RPKs"),
        "pathabundance": ("# Pathway", "_Abundance"),
        "pathcoverage": ("# Pathway", "_Coverage"),
    }
    sources = {kind: [] for kind in headers}
    statuses = []
    for sample in ("A", "B"):
        folder = tmp_path / sample
        folder.mkdir()
        (folder / "status.json").write_text(json.dumps({"status": "completed", "sample": sample}))
        statuses.append(folder / "status.json")
        for kind, (feature, suffix) in headers.items():
            path = folder / f"{sample}_{kind}.tsv"
            path.write_text(f"{feature}\t{sample}{suffix}\nfeature\t1\n")
            sources[kind].append(path)

    def join(command, **kwargs):
        kind = command[command.index("--file_name") + 1]
        Path(command[command.index("--output") + 1]).write_text(JOINED[kind])
        return subprocess.CompletedProcess(command, 0)

    monkeypatch.setattr(merge.subprocess, "run", join)
    out = tmp_path / "humann"
    merge.humann(
        ["A", "B"], statuses, sources["genefamilies"], sources["pathabundance"], sources["pathcoverage"], out
    )
    structure = {row["table"]: row for row in read(out / "table_structure.tsv")}
    genes = structure["genefamilies_joined.tsv"]
    assert (genes["value_unit"], genes["samples"]) == ("RPK", "2")
    assert (genes["unstratified_rows"], genes["stratified_rows"]) == ("3", "3")
    assert structure["pathcoverage_joined.tsv"]["value_unit"] == "coverage fraction (0 to 1)"
    # The joined values are the tool's own: unstratified rows give each sample's total, all rows double count.
    rows = read(out / "genefamilies_joined.tsv")
    for sample, expected in (("A", 100), ("B", 100)):
        column = f"{sample}_Abundance-RPKs"
        unstratified = sum(float(r[column]) for r in rows if "|" not in r["# Gene Family"])
        everything = sum(float(r[column]) for r in rows)
        assert unstratified == expected and everything > unstratified
    with pytest.raises(FileExistsError):
        merge.humann(
            ["A", "B"],
            statuses,
            sources["genefamilies"],
            sources["pathabundance"],
            sources["pathcoverage"],
            out,
        )
