"""Layout schema 2 (goal-takeover-framework, K3-K6): bind any import point, several completion markers,
declarative converters and the completeness check.

The earlier workflow is fictional ("tidepool", built on the "lagoon" run of test_layout_import.py): besides
reads, contigs, a vOTU catalog and abundance matrices it hands over products outside the eleven of
schema 1: recorded MinCED arrays (a JSON manifest with spacer FASTA and array GFF), MAG genomes and a
comma-separated MAG quality table whose column names and genome ids differ from ViroStack's. Its runs
are Nextflow-like: a trace file records every task.
"""

import csv
import hashlib
import json
import sys
from pathlib import Path

import pytest
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parent))
import test_layout_import as lagoon  # noqa: E402

ROOT = lagoon.ROOT
GENOME = ">contig_a\nACGTACGTACGTACGTACGT\n"

LAYOUT = """\
schema_version: 2
name: tidepool
description: The fictional Tidepool workflow, version 1 (a test fixture).
samples:
  folders: per_sample/*
sample_products:
  reads:
    columns:
      read1: per_sample/{sample}/trimmed/{sample}_R1.fq.gz
      read2: per_sample/{sample}/trimmed/{sample}_R2.fq.gz
  contigs:
    columns:
      contigs: per_sample/{sample}/assembly/contigs.fasta
run_products:
  catalog: vcat/representatives.fna
  clusters: vcat/clusters.tsv
  members:
    path: vcat/members.tsv
    id_column: joint_id
    sample_column: sample
  counts: quant/votu_counts.tsv
  tpm: quant/votu_tpm.tsv
  rpkm: quant/votu_rpkm.tsv
  mean_depth: quant/votu_depth.tsv
products:
  arrays:
    import: crispr.import_arrays
    path: crispr/arrays.json
  genomes:
    import: mag_catalog.genomes
    path: mags/genomes
  mag_quality:
    import: mag_catalog.quality_table
    path: mags/quality.csv
    convert:
      - delimiter: ","
      - rename_columns: {Bin: mag_id, Compl: completeness, Contam: contamination}
      - rewrite_ids: {column: mag_id, pattern: 'bin\\.(\\d+)', replacement: 'MAG_\\1'}
      - select_columns: [mag_id, completeness, contamination, selected, genome_sha256]
stages:
  binned:
    title: Tidepool binning
    markers:
      - table_row:
          path: done/catalog.tsv
          row: {column: step, value: catalog}
          status_column: state
          pass_value: OK
          sample_count_column: n_samples
      - files_exist:
          - mags/quality.csv
          - per_sample/{sample}/assembly/contigs.fasta
      - nextflow_trace:
          path: pipeline_info/trace.txt
          processes: [ASSEMBLE, BIN]
    sample_products: [reads, contigs]
    run_products: [catalog, clusters, members, counts, tpm, rpkm, mean_depth]
    products: [arrays, genomes, mag_quality]
    replaces: [qc, host_filter, assembly, viral_detection, viral_quality, viral_catalog, viral_abundance,
      sample_summary, mag_binning, mag_quality]
"""

TRACE_HEADER = "task_id\thash\tnative_id\tname\tstatus\texit\n"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def tidepool_run(base: Path) -> Path:
    """The lagoon catalog run plus CRISPR arrays, MAGs with a foreign quality table and a trace."""
    run = lagoon.lagoon_run(base, "catalog")
    arrays = run / "crispr"
    arrays.mkdir()
    samples = {}
    for sample in ("S1", "S2"):
        (arrays / f"{sample}.spacers.fa").write_text(f">{sample}_spacer1\nACGTACGTAC\n")
        (arrays / f"{sample}.arrays.gff").write_text("##gff-version 3\n")
        samples[sample] = {
            "assembly_sha256": sha(run / f"per_sample/{sample}/assembly/contigs.fasta"),
            "minced_version": "0.4.2",
            "min_repeats": 3,
            "spacer_id_style": "minced_raw",
            "spacers": {"path": f"{sample}.spacers.fa", "sha256": sha(arrays / f"{sample}.spacers.fa")},
            "arrays": {"path": f"{sample}.arrays.gff", "sha256": sha(arrays / f"{sample}.arrays.gff")},
        }
    (arrays / "arrays.json").write_text(json.dumps({"schema_version": 1, "samples": samples}))
    genomes = run / "mags/genomes"
    genomes.mkdir(parents=True)
    (genomes / "MAG_1.fa").write_text(GENOME)
    digest = hashlib.sha256(GENOME.encode()).hexdigest()
    (run / "mags/quality.csv").write_text(
        f"Bin,Compl,Contam,selected,genome_sha256,note\nbin.1,95.0,1.5,true,{digest},kept\n"
    )
    (run / "pipeline_info").mkdir()
    (run / "pipeline_info/trace.txt").write_text(
        TRACE_HEADER
        + "1\tab/1\t1\tTIDEPOOL:ASSEMBLE (S1)\tCOMPLETED\t0\n"
        + "2\tab/2\t2\tTIDEPOOL:ASSEMBLE (S2)\tFAILED\t137\n"
        + "3\tab/3\t3\tTIDEPOOL:ASSEMBLE (S2)\tCOMPLETED\t0\n"
        + "4\tab/4\t4\tTIDEPOOL:BIN (S1)\tCOMPLETED\t0\n"
        + "5\tab/5\t5\tTIDEPOOL:BIN (S2)\tCOMPLETED\t0\n"
    )
    return run


def recipe_with_crispr(base: Path) -> Path:
    """reads-to-virome-ecology with the crispr module on (it reads the recorded arrays)."""
    data = yaml.safe_load((ROOT / "config/recipes/reads-to-virome-ecology.yaml").read_text())
    data["name"] = "with-crispr"
    data["modules"].append({"name": "crispr", "enabled": True})
    path = base / "with-crispr.yaml"
    path.write_text(yaml.safe_dump(data, sort_keys=False))
    return path


def fill_databases(project: Path) -> None:
    """Fixture paths for every database the generated databases.yaml lists (not real databases)."""
    (project / "db/v232").mkdir(parents=True)
    (project / "db/v232/RefSeq.232.g2g.parquet").write_text("fixture")
    databases = project / "configs/from-tidepool/databases.yaml"
    names = yaml.safe_load(databases.read_text())
    databases.write_text(
        yaml.safe_dump({n: {"path": "db", "version": "232" if n == "vcontact3" else "x"} for n in names})
    )


def layout_file(base: Path, text: str = LAYOUT) -> Path:
    path = base / "layouts" / "tidepool.yaml"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return path


def init(base: Path, run: Path, project: Path, text: str = LAYOUT, crispr: bool = True):
    extra = ("--recipe", str(recipe_with_crispr(base))) if crispr else ()
    return lagoon.init(project, run, "binned", *extra, layout=layout_file(base / "l", text))


def refused(result, code: str, project: Path, *words: str) -> None:
    lagoon.assert_refused(result, code, project, *words)


def test_binds_products_outside_the_eleven_and_records_them(tmp_path):
    lagoon.needs_snakemake()
    run = tidepool_run(tmp_path)
    before = lagoon.snapshot(run)
    project = tmp_path / "study"
    result = init(tmp_path, run, project)
    assert result.returncode == 0, result.stderr
    assert lagoon.snapshot(run) == before

    config = project / "configs/from-tidepool/config.yaml"
    effective = yaml.safe_load(config.read_text())
    converted = project / "inputs/tidepool-converted/mag_quality/quality.csv"
    assert effective["modules"]["crispr"]["parameters"]["import_arrays"] == str(run / "crispr/arrays.json")
    assert effective["modules"]["mag_catalog"]["parameters"]["genomes"] == str(run / "mags/genomes")
    assert effective["modules"]["mag_catalog"]["parameters"]["quality_table"] == str(converted)
    assert effective["inputs"]["viral_catalog"] == str(run / "vcat/representatives.fna")
    assert (
        not effective["modules"]["mag_binning"]["enabled"]
        and not effective["modules"]["mag_quality"]["enabled"]
    )
    text = config.read_text()
    assert "crispr.parameters.import_arrays" in text and "Stage markers, all passed" in text

    with converted.open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert list(rows[0]) == ["mag_id", "completeness", "contamination", "selected", "genome_sha256"]
    assert rows[0]["mag_id"] == "MAG_1" and rows[0]["completeness"] == "95.0"

    record = json.loads((project / "inputs/imported-from-tidepool.json").read_text())
    assert record["layout_schema"] == 2
    assert record["bindings"]["arrays"] == {
        "import_point": "crispr.import_arrays",
        "field": "modules.crispr.parameters.import_arrays",
        "value": str(run / "crispr/arrays.json"),
        "bound": True,
    }
    [conversion] = record["converted"]
    assert conversion["source"] == {
        "path": str(run / "mags/quality.csv"),
        "sha256": sha(run / "mags/quality.csv"),
    }
    assert conversion["output"]["path"] == str(converted) and conversion["output"]["sha256"] == sha(converted)
    assert conversion["converter"][1] == {
        "rename_columns": {"Bin": "mag_id", "Compl": "completeness", "Contam": "contamination"}
    }
    types = [marker["type"] for marker in record["source"]["markers"]]
    assert types == ["table_row", "files_exist", "nextflow_trace"]
    assert record["source"]["markers"][2]["completed"] == {"ASSEMBLE": 2, "BIN": 2}
    roles = {entry["role"] for entry in record["files"]}
    assert {"crispr.import_arrays", "mag_catalog.genomes", "mag_catalog.quality_table"} <= roles

    fill_databases(project)
    planned = lagoon.pipeline("plan", config)
    assert planned.returncode == 0, planned.stderr
    rules = lagoon.planned_rules(planned)
    assert not rules & {"rule mag_binner", "rule mag_checkm2", "rule build_viral_catalog"}
    # The bound products are read: recorded arrays instead of MinCED, the MAGs imported as selected.
    assert {"rule crispr_import_arrays", "rule mag_import_selected"} <= rules, rules
    assert "rule crispr_arrays" not in rules


def test_a_binding_of_a_module_the_recipe_leaves_off_is_named_not_bound(tmp_path):
    lagoon.needs_snakemake()
    run = tidepool_run(tmp_path)
    project = tmp_path / "study"
    result = init(tmp_path, run, project, crispr=False)
    assert result.returncode == 0, result.stderr
    effective = yaml.safe_load((project / "configs/from-tidepool/config.yaml").read_text())
    assert "import_arrays" not in (effective["modules"].get("crispr", {}).get("parameters") or {})
    record = json.loads((project / "inputs/imported-from-tidepool.json").read_text())
    assert record["bindings"]["arrays"]["bound"] is False
    assert "not bound" in (project / "configs/from-tidepool/config.yaml").read_text()


def test_a_sample_product_fills_any_samples_column_and_converts_fasta_headers(tmp_path):
    lagoon.needs_snakemake()
    run = tidepool_run(tmp_path)
    text = LAYOUT.replace(
        "      contigs: per_sample/{sample}/assembly/contigs.fasta\nrun_products:",
        "      contigs: per_sample/{sample}/assembly/contigs.fasta\n"
        "    convert:\n"
        "      - rewrite_ids: {pattern: 'c(\\d+)', replacement: '{sample}_contig_\\1'}\n"
        "run_products:",
    )
    before = lagoon.snapshot(run)
    project = tmp_path / "study"
    result = init(tmp_path, run, project, text)
    assert result.returncode == 0, result.stderr
    assert lagoon.snapshot(run) == before
    with (project / "samples.tsv").open() as handle:
        rows = {row["sample"]: row for row in csv.DictReader(handle, delimiter="\t")}
    converted = Path(rows["S2"]["contigs"])
    assert converted == project / "inputs/tidepool-converted/contigs/S2/contigs.fasta"
    assert converted.read_text() == ">S2_contig_1\nACGTACGTACGTAC\n>S2_contig_2\nTTGACCAGTAGG\n"
    record = json.loads((project / "inputs/imported-from-tidepool.json").read_text())
    by_sample = {c.get("sample"): c for c in record["converted"]}
    assert by_sample["S2"]["column"] == "contigs" and by_sample["S2"]["output"]["sha256"] == sha(converted)


def test_unmatched_and_colliding_identifiers_are_refused_with_imp007(tmp_path):
    run = tidepool_run(tmp_path)
    before = lagoon.snapshot(run)
    assert "pattern: 'bin\\.(\\d+)'" in LAYOUT
    unmatched = LAYOUT.replace("pattern: 'bin\\.(\\d+)'", "pattern: 'mag\\.(\\d+)'")
    project = tmp_path / "a"
    refused(init(tmp_path, run, project, unmatched, crispr=False), "IMP007", project, "unmatched", "bin.1")
    quality = run / "mags/quality.csv"
    quality.write_text(
        quality.read_text() + quality.read_text().splitlines()[1].replace("bin.1", "bin.01") + "\n"
    )
    collision = LAYOUT.replace("pattern: 'bin\\.(\\d+)'", "pattern: 'bin\\.0*(\\d+)'")
    project = tmp_path / "b"
    refused(
        init(tmp_path, run, project, collision, crispr=False), "IMP007", project, "bin.1 and bin.01 -> MAG_1"
    )
    after = lagoon.snapshot(run)
    assert {k: v for k, v in after.items() if not k.endswith("quality.csv")} == {
        k: v for k, v in before.items() if not k.endswith("quality.csv")
    }


def test_a_converter_naming_an_absent_column_is_refused_with_imp007(tmp_path):
    run = tidepool_run(tmp_path)
    text = LAYOUT.replace("Bin: mag_id,", "Genome: mag_id,")
    project = tmp_path / "study"
    refused(init(tmp_path, run, project, text, crispr=False), "IMP007", project, "Genome", "lacks")


def test_a_failed_process_in_the_trace_is_refused_with_imp001(tmp_path):
    run = tidepool_run(tmp_path)
    trace = run / "pipeline_info/trace.txt"
    trace.write_text(trace.read_text().replace("TIDEPOOL:BIN (S2)\tCOMPLETED", "TIDEPOOL:BIN (S2)\tFAILED"))
    project = tmp_path / "study"
    refused(init(tmp_path, run, project, crispr=False), "IMP001", project, "BIN failed for TIDEPOOL:BIN (S2)")


def test_a_trace_without_a_task_per_sample_is_refused_with_imp001(tmp_path):
    run = tidepool_run(tmp_path)
    trace = run / "pipeline_info/trace.txt"
    trace.write_text("".join(line for line in trace.read_text().splitlines(True) if "BIN (S2)" not in line))
    project = tmp_path / "study"
    refused(init(tmp_path, run, project, crispr=False), "IMP001", project, "BIN completed 1 tasks", "(2)")


def test_a_missing_marker_file_means_the_stage_did_not_finish(tmp_path):
    run = tidepool_run(tmp_path)
    (run / "mags/quality.csv").unlink()
    project = tmp_path / "study"
    refused(init(tmp_path, run, project, crispr=False), "IMP001", project, "not finished", "mags/quality.csv")
    run2 = tidepool_run(tmp_path / "other")
    (run2 / "pipeline_info/trace.txt").unlink()
    project = tmp_path / "study2"
    refused(init(tmp_path, run2, project, crispr=False), "IMP001", project, "not finished", "trace.txt")


def test_an_empty_marker_file_is_refused_with_imp001(tmp_path):
    run = tidepool_run(tmp_path)
    (run / "per_sample/S2/assembly/contigs.fasta").write_text("")
    project = tmp_path / "study"
    refused(
        init(tmp_path, run, project, crispr=False), "IMP001", project, "empty", "S2/assembly/contigs.fasta"
    )


def test_a_needed_product_left_unbound_is_refused_with_imp008(tmp_path):
    lagoon.needs_snakemake()
    run = tidepool_run(tmp_path)
    text = LAYOUT.replace("products: [arrays, genomes, mag_quality]", "products: [arrays, genomes]")
    project = tmp_path / "study"
    result = init(tmp_path, run, project, text, crispr=False)
    refused(
        result,
        "IMP008",
        project,
        "mag_catalog.quality_table",
        "mag_catalog needs it",
        "mag_quality is replaced",
    )
    # Without the catalog binding, every module that reads the catalog names inputs.viral_catalog.
    text = LAYOUT.replace(
        "    run_products: [catalog, clusters, members, counts, tpm, rpkm, mean_depth]\n", ""
    )
    project = tmp_path / "study2"
    result = init(tmp_path, run, project, text, crispr=False)
    refused(
        result, "IMP008", project, "inputs.viral_catalog", "viral_annotation", "viral_catalog is replaced"
    )


BAD_LAYOUTS = [
    ("    import: crispr.import_arrays\n", "    import: crispr.arrays\n", "not an import point"),
    ("    import: crispr.import_arrays\n", "    import: samples.contigs\n", "bind it under sample_products"),
    (
        "    import: mag_catalog.genomes\n",
        "    import: inputs.viral_catalog\n",
        "binds an import point twice",
    ),
    (
        "    products: [arrays, genomes, mag_quality]\n",
        "    products: [arrays, bins]\n",
        "not in products: bins",
    ),
    ('      - delimiter: ","\n      - rename', "      - rename", "lacks: Bin"),
    ("      - files_exist:\n", "      - exists:\n", "one of table_row, files_exist"),
    ("    path: crispr/arrays.json\n", "    path: crispr/{sample}.json\n", "cannot contain {sample}"),
    ("      - select_columns", "      - sort_rows", "unknown step sort_rows"),
    ("    markers:\n", "    marker:\n", "must be 1"),
    ("          processes: [ASSEMBLE, BIN]\n", "          processes: ASSEMBLE\n", "list of names"),
]


@pytest.mark.parametrize("old, new, words", BAD_LAYOUTS, ids=[words for _, _, words in BAD_LAYOUTS])
def test_invalid_schema_2_layouts_are_refused(tmp_path, old, new, words):
    assert old in LAYOUT
    run = tidepool_run(tmp_path)
    project = tmp_path / "study"
    code = "IMP007" if words == "lacks: Bin" else "IMP005"
    result = init(tmp_path, run, project, LAYOUT.replace(old, new, 1), crispr=False)
    refused(result, code, project, words)
