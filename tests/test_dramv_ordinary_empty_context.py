"""DRAM-v through the rules' own commands: ordinary annotation, an empty catalog, VS2 context.

Audit V01. Each case runs the scripts as the rules call them: the viral_annotation adapter
(``run_tool.py``, with a stand-in ``DRAM-v.py`` on PATH that writes DRAM-v 1.4.6 column
layouts), the flag correction (``dramv_flags.py``) and the AMG wrapper (``guarded_evidence.py``).
For the empty catalog, CheckV, abundance and contamination flags come from their own scripts too.

* Ordinary ``DRAM-v.py annotate`` writes no ``auxiliary_score``. The flag correction required it
  and stopped; ordinary genes must now reach the AMG table as review evidence, never high
  confidence.
* An empty catalog: the producer writes ``no_candidates`` and a placeholder table. The flag
  correction read it as a gene table and stopped, and the AMG helper refused an abundance table
  without rows. Both must end in stated empty results.
* With exact VS2 context, only context-annotated genes can be high confidence.
"""

import csv
import json
import os
import subprocess
import sys
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "workflow/scripts"
ANNOTATION = yaml.safe_load((ROOT / "modules/viral_annotation/config.yaml").read_text())
AMG = yaml.safe_load((ROOT / "modules/amg_evidence/config.yaml").read_text())
CONTAMINATION = yaml.safe_load((ROOT / "modules/contamination_flags/config.yaml").read_text())

# Column layouts of DRAM-v 1.4.6 annotations.tsv: ordinary, and with a VirSorter2 affi file (-v).
ORDINARY = [
    "",
    "fasta",
    "scaffold",
    "gene_position",
    "start_position",
    "end_position",
    "strandedness",
    "rank",
    "kegg_id",
    "kegg_hit",
    "pfam_hits",
    "cazy_ids",
    "cazy_best_hit",
    "vogdb_id",
    "vogdb_categories",
    "is_transposon",
    "amg_flags",
]
WITH_CONTEXT = ORDINARY[:-2] + ["virsorter_category", "auxiliary_score"] + ORDINARY[-2:]

FAKE_DRAM = """#!{python}
import json, os, sys
from pathlib import Path

args = sys.argv[1:]
value = lambda flag: args[args.index(flag) + 1]
assert args[0] == "annotate"
# DRAM-v 1.4.6 keeps a sequence only when its length is at least --min_contig_size; shorter ones are skipped.
records, name = {{}}, None
for line in Path(value("-i")).read_text().splitlines():
    if line.startswith(">"):
        name = line[1:].split()[0]
        records[name] = ""
    elif line.strip():
        records[name] += line.strip()
minimum = int(value("--min_contig_size")) if "--min_contig_size" in args else 0
ids = [name for name, sequence in records.items() if len(sequence) >= minimum]
context = "-v" in args
fields = json.loads(os.environ["FAKE_DRAM_FIELDS"])["context" if context else "ordinary"]
genes = json.loads(Path(os.environ["FAKE_DRAM_GENES"]).read_text())
out = Path(value("-o"))
out.mkdir(parents=True)
with (out / "annotations.tsv").open("w") as handle:
    handle.write("\\t".join(fields) + "\\n")
    for scaffold in ids:
        for number, gene in enumerate(genes.get(scaffold, []), 1):
            row = dict.fromkeys(fields, "")
            row.update(
                {{
                    "": f"{{scaffold}}_{{number}}",
                    "fasta": "query",
                    "scaffold": scaffold,
                    "gene_position": str(number),
                    "start_position": str(gene["start"]),
                    "end_position": str(gene["end"]),
                    "strandedness": "1",
                    "rank": "D",
                    "kegg_hit": gene.get("kegg_hit", ""),
                    "pfam_hits": gene.get("pfam_hits", ""),
                    "is_transposon": "False",
                    "amg_flags": gene["flags"],
                }}
            )
            if context:
                row["virsorter_category"] = "1"
                row["auxiliary_score"] = str(gene["aux"])
            handle.write("\\t".join(row[field] for field in fields) + "\\n")
"""


def read(path):
    with Path(path).open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def run(command, env=None):
    result = subprocess.run([str(part) for part in command], capture_output=True, text=True, env=env)
    assert result.returncode == 0, result.stdout + result.stderr
    return result


def tools_env(tmp_path, genes):
    """PATH with the DRAM-v stand-in, and DRAM's constants for the flag correction."""
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    dram = bin_dir / "DRAM-v.py"
    dram.write_text(FAKE_DRAM.format(python=sys.executable))
    dram.chmod(0o755)
    site = tmp_path / "site/mag_annotator"
    site.mkdir(parents=True)
    (site / "__init__.py").write_text("")
    (site / "annotate_vgfs.py").write_text("CELL_ENTRY_CAZYS = {'GH23'}\nTRANSPOSON_PFAMS = {'PF01609'}\n")
    plan = tmp_path / "genes.json"
    plan.write_text(json.dumps(genes))
    return {
        **os.environ,
        "PATH": f"{bin_dir}{os.pathsep}{os.environ['PATH']}",
        "PYTHONPATH": str(tmp_path / "site"),
        "FAKE_DRAM_GENES": str(plan),
        "FAKE_DRAM_FIELDS": json.dumps({"ordinary": ORDINARY, "context": WITH_CONTEXT}),
    }


def annotate(tmp_path, env, catalog, context=None, min_length=None):
    """viral_annotation_tool for DRAM-v, then dramv_flag_correction, as the rules run them."""
    database = tmp_path / "dram_db"
    database.mkdir()
    (database / "CONFIG").write_text("{}\n")
    settings = {**ANNOTATION, "tools": {**ANNOTATION["tools"], "dramv": True}, "dramv_context": bool(context)}
    if min_length is not None:
        settings["dramv_min_length_bp"] = min_length
    out = tmp_path / "results/viral_annotation/dramv"
    command = [
        sys.executable,
        SCRIPTS / "annotation/run_tool.py",
        "--tool",
        "dramv",
        "--input",
        catalog,
        "--proteins",
        "",
        "--database",
        database,
        "--output",
        out,
        "--work",
        tmp_path / "work/viral_annotation/dramv",
        "--log",
        tmp_path / "logs/dramv.log",
        "--threads",
        "1",
        "--settings",
        json.dumps(settings),
    ]
    if context:
        command += ["--context-fasta", context[0], "--affi", context[1]]
    run(command, env)
    audit = out / "flag_correction"
    run(
        [
            sys.executable,
            SCRIPTS / "annotation/dramv_flags.py",
            "--native",
            out / "native.tsv",
            "--output",
            out / "annotations.tsv",
            "--audit",
            audit,
            "--producer-status",
            out / "status.json",
        ],
        env,
    )
    return out, json.loads((audit / "status.json").read_text())


def amg(tmp_path, annotations, quality, abundance, catalog):
    out = tmp_path / "results/amg_evidence"
    run(
        [
            sys.executable,
            SCRIPTS / "evidence/guarded_evidence.py",
            "amg",
            "--script",
            SCRIPTS / "evidence/build_joint_amg_evidence.py",
            "--annotations",
            annotations,
            "--checkv",
            quality,
            "--abundance",
            abundance,
            "--abundance-policy",
            "explicit",
            "--output",
            out / "genes.tsv",
            "--votu-summary",
            out / "votu_summary.tsv",
            "--qc-summary",
            out / "qc_summary.tsv",
            "--carriers",
            out / "carrier_selection.tsv",
            "--status",
            out / "status.json",
            "--max-contamination",
            AMG["max_contamination"],
            f"--catalog={catalog}",
            "--checkv-regions=",
            "--flags=",
            "--end-window",
            AMG["contig_end_window_bp"],
            "--mobile-window",
            AMG["mobile_gene_window"],
            "--mobile-pattern",
            AMG["mobile_gene_pattern"],
            "--demote-likely-bacterial",
            "false",
            "--likely-bacterial-carriers",
            "keep",
        ]
    )
    return out, json.loads((out / "status.json").read_text())


def catalog_inputs(tmp_path, records):
    catalog = tmp_path / "catalog.fna"
    catalog.write_text("".join(f">{name}\n{sequence}\n" for name, sequence in records.items()))
    quality = tmp_path / "quality_summary.tsv"
    quality.write_text(
        "contig_id\tcheckv_quality\tcompleteness\tcontamination\n"
        + "".join(f"{name}\tHigh-quality\t95\t0\n" for name in records)
    )
    abundance = tmp_path / "votu_tpm.tsv"
    abundance.write_text("vOTU\tS1\tS2\n" + "".join(f"{name}\t5.000000\t0.000000\n" for name in records))
    return catalog, quality, abundance


def test_ordinary_dramv_reaches_amg_as_review_evidence_only(tmp_path):
    catalog, quality, abundance = catalog_inputs(tmp_path, {"v1": "ACGT" * 1000})
    genes = {
        "v1": [
            {"start": 100, "end": 400, "flags": "M"},
            {"start": 600, "end": 900, "flags": ""},
            {"start": 1200, "end": 1500, "flags": "MK"},
        ]
    }
    env = tools_env(tmp_path, genes)
    out, flags = annotate(tmp_path, env, catalog)
    assert "auxiliary_score" not in (out / "native.tsv").read_text().splitlines()[0].split("\t")
    assert len(read(out / "evidence.tsv")) == 3  # ordinary annotation evidence, one row per gene
    assert flags["state"] == "completed" and flags["genes"] == 3
    assert flags["auxiliary_score_column"] == "absent" and flags["context_verified_genes"] == 0

    result, status = amg(tmp_path, out / "annotations.tsv", quality, abundance, catalog)
    rows = read(result / "genes.tsv")
    assert [(row["start_position"], row["amg_flags"]) for row in rows] == [("100", "M"), ("1200", "MK")]
    assert {row["evidence_tier"] for row in rows} == {"review"}
    assert all("auxiliary_context_missing" in row["review_reason"] for row in rows)
    assert status["state"] == "completed" and status["auxiliary_score_column"] == "absent"
    assert status["tiers"] == {"high_confidence": 0, "review": 2, "not_supported": 0}


def test_empty_catalog_ends_in_stated_empty_results(tmp_path):
    catalog = tmp_path / "catalog.fna"
    catalog.write_text("")
    env = tools_env(tmp_path, {})
    out, flags = annotate(tmp_path, env, catalog)
    assert json.loads((out / "status.json").read_text())["state"] == "empty_candidates"
    assert flags["state"] == "empty_candidates" and flags["genes"] == 0
    assert "DRAM-v was not run" in flags["reason"]
    assert read(out / "annotations.tsv") == []

    # CheckV and abundance as their own scripts write them for an empty catalog.
    quality_dir = tmp_path / "results/catalog_quality"
    run(
        [
            sys.executable,
            SCRIPTS / "catalogs/quality.py",
            "--input",
            catalog,
            "--database",
            tmp_path,
            "--output",
            quality_dir,
            "--work",
            tmp_path / "work/checkv",
            "--log",
            tmp_path / "logs/checkv.log",
            "--settings",
            "{}",
        ]
    )
    samples = tmp_path / "samples.tsv"
    samples.write_text("sample\tread1\tread2\nS1\ta\tb\nS2\tc\td\n")
    mapping = tmp_path / "mapping"
    for sample in ("S1", "S2"):  # what map_reads.py records for an empty catalog
        (mapping / sample).mkdir(parents=True)
        (mapping / sample / "status.json").write_text(json.dumps({"state": "no_candidates"}))
    abundance_dir = tmp_path / "results/viral_abundance"
    run(
        [
            sys.executable,
            SCRIPTS / "abundance/breadth_filtered.py",
            "--samples",
            samples,
            "--catalog",
            catalog,
            "--mapping-dir",
            mapping,
            "--output",
            abundance_dir,
            "--min-reference-coverage-percent",
            "90",
        ]
    )

    result, status = amg(
        tmp_path,
        out / "annotations.tsv",
        quality_dir / "quality_summary.tsv",
        abundance_dir / "votu_tpm.tsv",
        catalog,
    )
    assert read(result / "genes.tsv") == [] and read(result / "votu_summary.tsv") == []
    assert status["state"] == "empty_candidates"
    assert (status["dramv_genes"], status["checkv_rows"], status["abundance_rows"]) == (0, 0, 0)

    # The other consumer of the corrected table reads it with its default columns.
    genomad = tmp_path / "classification.tsv"
    genomad.write_text("seq_name\tchromosome_score\tplasmid_score\tvirus_score\n")
    run(
        [
            sys.executable,
            SCRIPTS / "contamination/flags.py",
            "--catalog",
            catalog,
            f"--genomad={genomad}",
            f"--dramv={out / 'annotations.tsv'}",
            "--min-ribosomal-genes",
            CONTAMINATION["min_ribosomal_protein_genes"],
            "--ribosomal-pattern",
            CONTAMINATION["ribosomal_protein_pattern"],
            "--ribosomal-columns",
            *CONTAMINATION["ribosomal_protein_columns"],
            "--outdir",
            tmp_path / "results/contamination_flags",
        ]
    )
    assert json.loads((tmp_path / "results/contamination_flags/status.json").read_text())["state"] == (
        "empty_candidates"
    )


def test_only_exact_context_genes_can_be_high_confidence(tmp_path):
    v1, v2 = "ACGTTGCA" * 500, "TTGACCGA" * 500
    catalog, quality, abundance = catalog_inputs(tmp_path, {"v1": v1, "v2": v2})
    context_fasta = tmp_path / "context.fna"
    context_fasta.write_text(f">v1-cat_1\n{v1}\n")  # VS2 --prep-for-dramv output: v1 exactly
    affi = tmp_path / "affi.tab"
    affi.write_text(">v1|2|l\nv1__1|100|400|+|x|x|x|x|x|x|x|x\nv1__2|1200|1500|+|x|x|x|x|x|x|x|x\n")
    genes = {
        "v1": [{"start": 100, "end": 400, "flags": "M"}, {"start": 1200, "end": 1500, "flags": "M"}],
        "v1-cat_1": [
            {"start": 100, "end": 400, "flags": "M", "aux": 2},
            {"start": 1200, "end": 1500, "flags": "M", "aux": 4},
        ],
        "v2": [{"start": 100, "end": 400, "flags": "M"}],
    }
    env = tools_env(tmp_path, genes)
    out, flags = annotate(tmp_path, env, catalog, context=(context_fasta, affi))
    assert flags["state"] == "completed" and flags["auxiliary_score_column"] == "present"
    assert flags["context_verified_genes"] == 2

    result, status = amg(tmp_path, out / "annotations.tsv", quality, abundance, catalog)
    tiers = {(row["scaffold"], row["start_position"]): row for row in read(result / "genes.tsv")}
    assert tiers[("v1", "100")]["evidence_tier"] == "high_confidence"
    assert tiers[("v1", "100")]["context_status"] == "exact_sequence_verified"
    assert tiers[("v1", "1200")]["evidence_tier"] == "review"  # auxiliary score 4
    assert "auxiliary_score_not_high_confidence" in tiers[("v1", "1200")]["review_reason"]
    assert tiers[("v2", "100")]["evidence_tier"] == "review"
    assert tiers[("v2", "100")]["context_status"] == "ordinary_annotation_only"
    assert "auxiliary_context_missing" in tiers[("v2", "100")]["review_reason"]
    assert status["state"] == "completed" and status["context_verified_genes"] == 2
    assert status["tiers"] == {"high_confidence": 1, "review": 2, "not_supported": 0}


def short_and_long_context(tmp_path):
    """Two exact-context catalog members, 1,800 and 2,700 bp, and the genes a DRAM-v stand-in finds in them."""
    short, long = "ACGTTGCA" * 225, "TTGACCGA" * 337 + "T"  # 1800 and 2697 bp
    catalog, _, _ = catalog_inputs(tmp_path, {"v1": short, "v2": long})
    context_fasta = tmp_path / "context.fna"
    context_fasta.write_text(f">v1-cat_1\n{short}\n>v2-cat_1\n{long}\n")
    affi = tmp_path / "affi.tab"
    affi.write_text(
        ">v1|2|l\nv1__1|100|400|+|x|x|x|x|x|x|x|x\n>v2|2|l\nv2__1|100|400|+|x|x|x|x|x|x|x|x\n"
        "v2__2|1200|1500|+|x|x|x|x|x|x|x|x\n"
    )
    genes = {
        "v1": [{"start": 100, "end": 400, "flags": "M"}],
        "v1-cat_1": [{"start": 100, "end": 400, "flags": "M", "aux": 2}],
        "v2": [{"start": 100, "end": 400, "flags": "M"}, {"start": 1200, "end": 1500, "flags": "M"}],
        "v2-cat_1": [
            {"start": 100, "end": 400, "flags": "M", "aux": 2},
            {"start": 1200, "end": 1500, "flags": "M", "aux": 1},
        ],
    }
    return catalog, (context_fasta, affi), genes


def test_context_sequence_below_the_dramv_length_threshold_is_not_annotated_and_the_rest_completes(tmp_path):
    """V38: DRAM-v legally skips a sequence shorter than dramv_min_length_bp; the long one keeps its result."""
    catalog, context, genes = short_and_long_context(tmp_path)
    env = tools_env(tmp_path, genes)
    out, flags = annotate(tmp_path, env, catalog, context=context, min_length=2500)
    assert flags["state"] == "completed" and flags["context_verified_genes"] == 2
    rows = read(out / "annotations.tsv")
    assert {(row["scaffold"], row["start_position"]) for row in rows} == {("v2", "100"), ("v2", "1200")}
    assert {row["context_status"] for row in rows} == {"exact_sequence_verified"}
    receipt = json.loads((out / "context_receipt.json").read_text())
    assert receipt["context_replaced_scaffolds"] == 1
    assert receipt["context_below_min_length_scaffolds"] == ["v1"]
    assert receipt["min_length_bp"] == 2500
    assert json.loads((out / "status.json").read_text())["state"] == "completed"


def test_context_with_every_sequence_below_the_threshold_completes_without_context_rows(tmp_path):
    catalog, context, genes = short_and_long_context(tmp_path)
    env = tools_env(tmp_path, genes)
    out, flags = annotate(tmp_path, env, catalog, context=context, min_length=5000)
    assert flags["state"] == "no_hits"  # nothing annotated, and the producer says so
    assert read(out / "annotations.tsv") == []
    receipt = json.loads((out / "context_receipt.json").read_text())
    assert receipt["context_below_min_length_scaffolds"] == ["v1", "v2"]


def test_context_threshold_that_keeps_every_sequence_is_unchanged(tmp_path):
    """V38 non-empty control: with a threshold both sequences pass the result is what it was before the fix."""
    catalog, context, genes = short_and_long_context(tmp_path)
    env = tools_env(tmp_path, genes)
    out, flags = annotate(tmp_path, env, catalog, context=context, min_length=1000)
    assert flags["state"] == "completed" and flags["context_verified_genes"] == 3
    rows = read(out / "annotations.tsv")
    assert sorted((r["scaffold"], r["start_position"], r["auxiliary_score"]) for r in rows) == [
        ("v1", "100", "2"),
        ("v2", "100", "2"),
        ("v2", "1200", "1"),
    ]
    receipt = json.loads((out / "context_receipt.json").read_text())
    assert receipt["context_replaced_scaffolds"] == 2 and receipt["context_below_min_length_scaffolds"] == []


def test_context_merge_still_requires_annotation_for_a_sequence_long_enough(tmp_path):
    """V38: the strict check stays for a sequence DRAM-v should have annotated."""
    from importlib import util

    spec = util.spec_from_file_location("dramv_context", SCRIPTS / "annotation/dramv_context.py")
    module = util.module_from_spec(spec)
    sys.path.insert(0, str(SCRIPTS / "annotation"))
    spec.loader.exec_module(module)
    catalog, context, _ = short_and_long_context(tmp_path)
    prepared = tmp_path / "prepared"
    module.prepare(catalog, context[0], context[1], prepared)
    header = "scaffold\tstart_position\tend_position\tauxiliary_score\tcontext_status\n"
    ordinary = tmp_path / "ordinary.tsv"
    ordinary.write_text("scaffold\tstart_position\tend_position\n")
    only_short = tmp_path / "only_short.tsv"
    only_short.write_text(header + "v1\t100\t400\t2\texact_sequence_verified\n")
    try:
        module.merge(
            ordinary,
            only_short,
            prepared / "id_map.tsv",
            catalog,
            tmp_path / "m.tsv",
            tmp_path / "r.json",
            min_length_bp=2500,
        )
    except ValueError as error:
        assert "must cover every prepared exact-context scaffold" in str(error)
    else:
        raise AssertionError("a long exact-context sequence without annotation must still stop the merge")


def helper(tmp_path, annotations, abundance):
    quality = tmp_path / "quality.tsv"
    quality.write_text("contig_id\tcheckv_quality\tcompleteness\tcontamination\n")
    return subprocess.run(
        [
            sys.executable,
            str(SCRIPTS / "evidence/build_joint_amg_evidence.py"),
            "--annotations",
            str(annotations),
            "--checkv",
            str(quality),
            "--abundance",
            str(abundance),
            "--abundance-policy",
            "explicit",
            "--output",
            str(tmp_path / "genes.tsv"),
            "--votu-summary",
            str(tmp_path / "votu.tsv"),
            "--qc-summary",
            str(tmp_path / "qc.tsv"),
        ],
        capture_output=True,
        text=True,
    )


def test_amg_helper_accepts_empty_abundance_only_with_a_vOTU_column_and_no_genes(tmp_path):
    annotations = tmp_path / "annotations.tsv"
    annotations.write_text("\tscaffold\tstart_position\tend_position\tamg_flags\n")
    abundance = tmp_path / "votu_tpm.tsv"
    abundance.write_text("vOTU\tS1\n")
    result = helper(tmp_path, annotations, abundance)
    assert result.returncode == 0, result.stderr
    assert (tmp_path / "genes.tsv").read_text().startswith("scaffold\t")
    abundance.write_text("name\tS1\nv1\t2\n")  # no vOTU column: still an error
    result = helper(tmp_path, annotations, abundance)
    assert result.returncode != 0 and "no recognizable vOTU column" in result.stderr
    abundance.write_text("vOTU\tS1\n")
    annotations.write_text("\tscaffold\tstart_position\tend_position\tamg_flags\ng1\tv1\t1\t9\tM\n")
    result = helper(tmp_path, annotations, abundance)  # a gene without abundance stays an error
    assert result.returncode != 0 and "missing from CheckV/abundance" in result.stderr
