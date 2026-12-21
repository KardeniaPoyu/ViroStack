"""Evidence adapters: source equivalence and dependency wiring with synthetic inputs."""

import csv
import importlib.util
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
SOURCES = Path(os.environ["VIROME_MIGRATION_SOURCE"]) if os.environ.get("VIROME_MIGRATION_SOURCE") else None
SCRIPTS = ROOT / "workflow/scripts/evidence"


def write(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(data)
    return path


def fixture(tmp):
    annotation = write(
        tmp / "annotation.tsv",
        "scaffold\tstart_position\tend_position\tamg_flags\tauxiliary_score\tko_id\tkegg_hit\tis_transposon"
        + "\tcontext_status\n"
        + "v1\t1\t30\tM\t2\tK00001\tintegrase\ttrue\texact_sequence_verified\n",
    )
    # Contamination 0: without CheckV region coordinates, above 0 keeps genes in review (B4-D8).
    quality = write(
        tmp / "quality.tsv", "contig_id\tcheckv_quality\tcontamination\n" + "v1\tHigh-quality\t0\n"
    )
    wide = write(tmp / "wide.tsv", "vOTU\ts1\ns1_fake\t0\nv1\t2\n")
    master = write(tmp / "master.tsv", "votu\tdramv_ko_ids\teggnog_ko\nv1\tK00001\t\n")
    abundance = write(tmp / "abundance.tsv", "sample_id\tvotu\ttpm\tmapped_reads\ns1\tv1\t2\t5\n")
    metadata = write(tmp / "metadata.tsv", "sample_id\ns1\n")
    kegg = tmp / "mapping"
    kegg.mkdir()
    for layer, ident in [("pathway", "map00001"), ("module", "M00001"), ("brite", "br00001")]:
        write(kegg / f"ko_to_{layer}.tsv", f"K00001\t{ident}\n")
        write(kegg / f"{layer}_list.tsv", f"{ident}\tname\n")
    return annotation, quality, wide, master, abundance, metadata, kegg


def execute(script, args):
    return subprocess.run([sys.executable, str(script), *map(str, args)], capture_output=True, text=True)


# The byte-for-byte copy check of the three helpers against the source workflow is retired: all three
# were reformatted with ruff (a8c504c, no behaviour change), the AMG helper changed on purpose in audit
# V07-V09 and the KEGG aggregator in V08 and V10, so the files can never be copies again. What must
# still match the source is checked on outputs in test_migrated_helpers_match_source_on_same_fixtures.


def test_amg_and_mge_outputs_and_missing_identity(tmp_path):
    annotation, quality, wide, *_ = fixture(tmp_path)
    out = tmp_path / "amg"
    args = [
        "--annotations",
        annotation,
        "--checkv",
        quality,
        "--abundance",
        wide,
        "--abundance-policy",
        "explicit",
        "--output",
        out / "genes.tsv",
        "--votu-summary",
        out / "votu.tsv",
        "--qc-summary",
        out / "qc.tsv",
    ]
    r = execute(SCRIPTS / "build_joint_amg_evidence.py", args)
    assert r.returncode == 0, r.stderr
    assert "\thigh_confidence\t" in (out / "genes.tsv").read_text()
    mge = tmp_path / "mge"
    r = execute(
        SCRIPTS / "build_mge_evidence.py", ["--annotation", annotation, "--abundance", wide, "--outdir", mge]
    )
    assert r.returncode == 0, r.stderr
    carrier = (mge / "mge_carrier_abundance.tsv").read_text()
    assert "v1\t2" in carrier and "not individual gene abundance" in carrier
    quality.write_text("contig_id\tcheckv_quality\tcontamination\nv2\tHigh-quality\t1\n")
    r = execute(SCRIPTS / "build_joint_amg_evidence.py", args)
    assert r.returncode != 0 and "missing from CheckV/abundance" in r.stderr


def test_kegg_uses_long_abundance_and_missing_is_not_zero(tmp_path):
    _, _, _, master, abundance, metadata, kegg = fixture(tmp_path)
    out = tmp_path / "out"
    args = [
        "--master",
        master,
        "--abundance",
        abundance,
        "--metadata",
        metadata,
        "--kofam-dir",
        kegg,
        "--outdir",
        out,
    ]
    r = execute(SCRIPTS / "aggregate_kegg_modules.py", args)
    assert r.returncode == 0, r.stderr
    assert "map00001\tname\t2.0" in (out / "kegg_pathway_tpm.tsv").read_text()
    assert "map00001\tname\t5.0" in (out / "kegg_pathway_mapped_reads.tsv").read_text()
    metadata.write_text("sample_id\ns1\ns2\n")
    r = execute(SCRIPTS / "aggregate_kegg_modules.py", args)
    assert r.returncode != 0 and "must cover every catalog" in r.stderr


def test_wide_to_long_preserves_zero_and_rejects_missing_carriers(tmp_path):
    spec = importlib.util.spec_from_file_location("abundance_adapter", SCRIPTS / "abundance_adapter.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    tpm = write(tmp_path / "tpm.tsv", "vOTU\ts1\ns2\n")
    tpm.write_text("vOTU\ts1\ts2\nv1\t0\t2.5\n")
    counts = write(tmp_path / "counts.tsv", "vOTU\ts2\ts1\nv1\t3\t0\n")
    samples = write(tmp_path / "samples.tsv", "sample\ns1\ns2\n")
    out = tmp_path / "out" / "long.tsv"
    meta = tmp_path / "out" / "meta.tsv"
    module.convert(tpm, counts, samples, out, meta)
    assert out.read_text().splitlines() == [
        "sample_id\tvotu\ttpm\tmapped_reads",
        "s1\tv1\t0\t0",
        "s2\tv1\t2.5\t3",
    ]
    counts.write_text("vOTU\ts1\ts2\nv2\t0\t3\n")
    with pytest.raises(ValueError, match="missing is not zero"):
        module.convert(tpm, counts, samples, out, meta)


SNAKEMAKE = shutil.which("snakemake")


@pytest.mark.skipif(not SNAKEMAKE, reason="Snakemake unavailable")
@pytest.mark.parametrize("kind", ["amg", "mge", "kegg"])
def test_native_dag_with_explicit_inputs(tmp_path, kind):
    annotation, quality, wide, master, abundance, metadata, kegg = fixture(tmp_path)
    write(tmp_path / "samples.tsv", "sample\ns1\n")
    write(
        tmp_path / "databases.yaml",
        yaml.safe_dump({"kegg_mapping": {"path": str(kegg), "version": "fixture"}}),
    )
    if kind == "amg":
        modules = {
            "amg_evidence": {
                "enabled": True,
                "parameters": {
                    "annotations": str(annotation),
                    "quality_summary": str(quality),
                    "abundance": str(wide),
                },
            }
        }
    elif kind == "mge":
        modules = {
            "functional_summary": {
                "enabled": True,
                "parameters": {
                    "mge": {"enabled": True, "annotations": str(annotation), "abundance": str(wide)}
                },
            }
        }
    else:
        modules = {
            "functional_summary": {
                "enabled": True,
                "parameters": {
                    "kegg": {
                        "enabled": True,
                        "master": str(master),
                        "abundance": str(abundance),
                        "metadata": str(metadata),
                    }
                },
            }
        }
    config = {
        "schema_version": 1,
        "project": {"id": "fixture", "root": str(tmp_path)},
        "assay": "metagenome",
        "samples": "samples.tsv",
        "run": {"directory": "runs/one"},
        "databases": "databases.yaml",
        "modules": modules,
    }
    cfg = write(tmp_path / "config.yaml", yaml.safe_dump(config))
    cmd = [
        SNAKEMAKE,
        "-s",
        str(ROOT / "workflow/Snakefile"),
        "--configfile",
        str(cfg),
        "--directory",
        str(tmp_path),
        "--runtime-source-cache-path",
        str(tmp_path / "cache"),
        "--cores",
        "2",
        "--dry-run",
        "--rerun-triggers",
        "mtime",
    ]
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=90)
    assert r.returncode == 0, r.stdout + r.stderr
    assert "rule evidence_" + kind + ":" in r.stdout


# Outputs that must still be what the source workflow writes on the same fixture. Everything else
# changed on purpose and is listed with its reason; the manifest (paths, hashes, new keys) is not compared.
SAME_BYTES = [
    "mge/mge_gene_evidence.tsv",
    "mge/mge_votu_summary.tsv",
    "mge/mge_carrier_abundance.tsv",
    "mge/mge_evidence_manifest.tsv",
    "amg/qc.tsv",
    *[
        f"kegg/kegg_{layer}_{m}.tsv"
        for layer in ("pathway", "module", "brite")
        for m in ("tpm", "mapped_reads")
    ],
]
# Source columns whose definition changed on purpose; every other source column must hold the same values.
CHANGED_COLUMNS = {
    # V07: the tier is gene evidence only (exact context, CheckV host regions; no abundance).
    "amg/genes.tsv": {"evidence_tier", "review_reason"},
    # V07 tier counts; V09: amg_gene_count counts M without A/V/P/T only.
    "amg/votu.tsv": {
        "amg_gene_count",
        "high_confidence_gene_count",
        "review_gene_count",
        "not_supported_gene_count",
        "votu_evidence_tier",
    },
    "kegg/kegg_ko_pathway_module_brite_detail.tsv": set(),
}
# V10: the detail table's repeated vOTU values were renamed, with the same values.
RENAMED_COLUMNS = {"tpm": "votu_tpm_repeated", "mapped_reads": "votu_mapped_reads_repeated"}


def read_rows(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def test_migrated_helpers_match_source_on_same_fixtures(tmp_path):
    """The three helpers still do what the source workflow's do, except where they changed on purpose.

    The MGE helper's outputs, the AMG QC summary and the six KEGG category matrices must be byte-identical.
    The AMG gene and vOTU tables and the KEGG detail table must keep every source row and every source
    column with the same values, apart from the columns listed in CHANGED_COLUMNS (audit V07, V09) and
    the renamed detail columns (V10); the migrated tables may add columns. Byte equality of these three
    tables, and of the KEGG manifest, was retired after the audit batches 2 and 3.
    """
    if SOURCES is None or not (SOURCES / "scripts/common/evidence/build_joint_amg_evidence.py").exists():
        pytest.skip("Optional migration comparison source unavailable")
    annotation, quality, wide, master, abundance, metadata, kegg = fixture(tmp_path)
    for side, base in [("source", SOURCES), ("migrated", ROOT)]:
        root = tmp_path / side
        amg = base / (
            "scripts/common/evidence/build_joint_amg_evidence.py"
            if side == "source"
            else "workflow/scripts/evidence/build_joint_amg_evidence.py"
        )
        mge = base / (
            "scripts/common/analysis/build_mge_evidence.py"
            if side == "source"
            else "workflow/scripts/evidence/build_mge_evidence.py"
        )
        aggreg = base / (
            "scripts/common/tables/aggregate_kegg_modules.py"
            if side == "source"
            else "workflow/scripts/evidence/aggregate_kegg_modules.py"
        )
        calls = [
            (
                amg,
                [
                    "--annotations",
                    annotation,
                    "--checkv",
                    quality,
                    "--abundance",
                    wide,
                    *(["--abundance-policy", "explicit"] if side == "migrated" else []),
                    "--output",
                    root / "amg/genes.tsv",
                    "--votu-summary",
                    root / "amg/votu.tsv",
                    "--qc-summary",
                    root / "amg/qc.tsv",
                ],
            ),
            (mge, ["--annotation", annotation, "--abundance", wide, "--outdir", root / "mge"]),
            (
                aggreg,
                [
                    "--master",
                    master,
                    "--abundance",
                    abundance,
                    "--metadata",
                    metadata,
                    "--kofam-dir",
                    kegg,
                    "--outdir",
                    root / "kegg",
                ],
            ),
        ]
        for script, args in calls:
            result = execute(script, args)
            assert result.returncode == 0, result.stderr
    source, migrated = tmp_path / "source", tmp_path / "migrated"
    for name in SAME_BYTES:
        assert (source / name).read_bytes() == (migrated / name).read_bytes(), name
    for name, changed in CHANGED_COLUMNS.items():
        before, after = read_rows(source / name), read_rows(migrated / name)
        assert len(before) == len(after) > 0, name
        for old, new in zip(before, after):
            kept = {RENAMED_COLUMNS.get(k, k): v for k, v in old.items() if k not in changed}
            assert {k: new.get(k) for k in kept} == kept, name
    compared = set(SAME_BYTES) | set(CHANGED_COLUMNS) | {"kegg/kegg_aggregation_manifest.json"}
    written = {str(path.relative_to(source)) for path in source.rglob("*") if path.is_file()}
    assert written <= compared, written - compared  # a new source output needs a decision here


@pytest.mark.skipif(not SNAKEMAKE, reason="Snakemake unavailable")
def test_native_dag_connects_enabled_producers(tmp_path):
    _, _, _, _, _, _, kegg = fixture(tmp_path)
    write(tmp_path / "samples.tsv", "sample\tread1\tread2\ns1\tr1.fq\tr2.fq\n")
    write(tmp_path / "r1.fq", "@x\nACGT\n+\nIIII\n")
    write(tmp_path / "r2.fq", "@x\nACGT\n+\nIIII\n")
    write(tmp_path / "viral.fna", ">v1\nACGT\n")
    for d in ("dramv", "checkv"):
        (tmp_path / d).mkdir()
    write(
        tmp_path / "databases.yaml",
        yaml.safe_dump(
            {
                name: {"path": str(tmp_path / name), "version": "fixture"}
                for name in ("dramv", "checkv", "mapping")
            }
            | {"kegg_mapping": {"path": str(kegg), "version": "fixture"}}
        ),
    )
    modules = {
        "viral_annotation": {"enabled": True, "parameters": {"tools": {"dramv": True}}},
        "viral_abundance": {"enabled": True},
        "catalog_quality": {"enabled": True},
        "result_summary": {"enabled": True},
        "amg_evidence": {"enabled": True},
        "functional_summary": {
            "enabled": True,
            "parameters": {"mge": {"enabled": True}, "kegg": {"enabled": True}},
        },
    }
    config = {
        "schema_version": 1,
        "project": {"id": "fixture", "root": str(tmp_path)},
        "assay": "metagenome",
        "samples": "samples.tsv",
        "run": {"directory": "runs/one"},
        "databases": "databases.yaml",
        "inputs": {"viral_catalog": "viral.fna"},
        "modules": modules,
    }
    cfg = write(tmp_path / "config.yaml", yaml.safe_dump(config))
    cmd = [
        SNAKEMAKE,
        "-s",
        str(ROOT / "workflow/Snakefile"),
        "--configfile",
        str(cfg),
        "--directory",
        str(tmp_path),
        "--runtime-source-cache-path",
        str(tmp_path / "cache"),
        "--cores",
        "2",
        "--dry-run",
        "--rerun-triggers",
        "mtime",
    ]
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=90)
    assert r.returncode == 0, r.stdout + r.stderr
    for rule in (
        "assess_catalog_quality",
        "viral_annotation_tool",
        "summarize_viral_abundance",
        "publish_typed_summary",
        "evidence_amg",
        "evidence_mge",
        "evidence_kegg_abundance_adapter",
        "evidence_kegg",
    ):
        assert "rule " + rule + ":" in r.stdout
    for rule in ("evidence_kegg_abundance_adapter", "evidence_amg"):
        block = r.stdout.split("rule " + rule + ":")[1].split("\n\n")[0]
        # the default abundance policy, CoverM primary (decision B3-D3)
        assert "results/viral_abundance/coverm_primary/votu_tpm.tsv" in block, rule


@pytest.mark.skipif(not SNAKEMAKE, reason="Snakemake unavailable")
def test_disabled_evidence_modules_do_not_declare_rules(tmp_path):
    write(tmp_path / "samples.tsv", "sample\tread1\tread2\ns1\tr1.fq\tr2.fq\n")
    for name in ("r1.fq", "r2.fq"):
        write(tmp_path / name, "@x\nACGT\n+\nIIII\n")
    cfg = write(
        tmp_path / "config.yaml",
        yaml.safe_dump(
            {
                "schema_version": 1,
                "project": {"id": "fixture", "root": str(tmp_path)},
                "assay": "metagenome",
                "samples": "samples.tsv",
                "run": {"directory": "runs/one"},
                "modules": {
                    "qc": {"enabled": True},
                    "amg_evidence": {"enabled": False},
                    "functional_summary": {
                        "enabled": False,
                        "parameters": {"mge": {"enabled": True}, "kegg": {"enabled": True}},
                    },
                },
            }
        ),
    )
    cmd = [
        SNAKEMAKE,
        "-s",
        str(ROOT / "workflow/Snakefile"),
        "--configfile",
        str(cfg),
        "--directory",
        str(tmp_path),
        "--runtime-source-cache-path",
        str(tmp_path / "cache"),
        "--list-rules",
    ]
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=90)
    assert r.returncode == 0, r.stdout + r.stderr
    assert (
        "evidence_amg" not in r.stdout and "evidence_mge" not in r.stdout and "evidence_kegg" not in r.stdout
    )


def test_amg_helper_puts_ordinary_or_unknown_context_in_review_and_preserves_zero_hit(tmp_path):
    """The helper itself keeps a non-exact context out of high confidence (audit V07); the guard stays."""
    annotation, quality, wide, *_ = fixture(tmp_path)
    out = tmp_path / "guarded"
    command = [
        sys.executable,
        str(SCRIPTS / "guarded_evidence.py"),
        "amg",
        "--script",
        str(SCRIPTS / "build_joint_amg_evidence.py"),
        "--annotations",
        str(annotation),
        "--checkv",
        str(quality),
        "--abundance",
        str(wide),
        "--abundance-policy",
        "explicit",
        "--output",
        str(out / "genes.tsv"),
        "--votu-summary",
        str(out / "votu.tsv"),
        "--qc-summary",
        str(out / "qc.tsv"),
        "--carriers",
        str(out / "carriers.tsv"),
        "--status",
        str(out / "status.json"),
        "--max-contamination",
        "5",
        "--catalog",
        "",
        "--checkv-regions",
        "",
        "--flags",
        "",
        "--end-window",
        "5000",
        "--mobile-window",
        "2",
        "--mobile-pattern",
        "transpos|integrase",
        "--demote-likely-bacterial",
        "false",
        "--likely-bacterial-carriers",
        "keep",
    ]
    header = annotation.read_text().splitlines()[0]
    row = annotation.read_text().splitlines()[1].rsplit("\t", 1)[0]
    for state in ("ordinary_annotation_only", "not_supplied", ""):
        annotation.write_text(header + "\n" + row + "\t" + state + "\n")
        r = subprocess.run(command, capture_output=True, text=True)
        assert r.returncode == 0, r.stderr
        gene = (out / "genes.tsv").read_text().splitlines()[1]
        assert "\treview\t" in gene and "context_not_exact_sequence_verified" in gene
    annotation.write_text(header + "\n" + row + "\texact_sequence_verified\n")
    r = subprocess.run(command, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    assert "\thigh_confidence\t" in (out / "genes.tsv").read_text()
    annotation.write_text(
        header + "\n" + row.replace("\tM\t2\t", "\tF\t2\t") + "\tordinary_annotation_only\n"
    )
    r = subprocess.run(command, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    assert len((out / "genes.tsv").read_text().splitlines()) == 1


def test_kegg_guard_distinguishes_not_run_from_real_zero_hits(tmp_path):
    annotation, quality, wide, master, abundance, metadata, kegg = fixture(tmp_path)
    out = tmp_path / "guarded-kegg"
    command = [
        sys.executable,
        str(SCRIPTS / "guarded_evidence.py"),
        "kegg",
        "--script",
        str(SCRIPTS / "aggregate_kegg_modules.py"),
        "--master",
        str(master),
        "--abundance",
        str(abundance),
        "--metadata",
        str(metadata),
        "--kofam-dir",
        str(kegg),
        "--outdir",
        str(out),
        "--likely-bacterial-carriers",
        "keep",
    ]
    for data in (
        "votu\tdramv_ko_ids\nv1\tK00001\n",
        "votu\tdramv_state\teggnog_state\tdramv_ko_ids\nv1\tnot_run\tno_hits\tK00001\n",
    ):
        master.write_text(data)
        r = subprocess.run(command, capture_output=True, text=True)
        assert r.returncode != 0
        assert not (out / "kegg_aggregation_manifest.json").exists()
    # No KO source ran: header-only tables with the state unavailable, not a zero-hit result (audit V34;
    # this stopped before 2026-11-20). A search without KO is no_hits; an earlier table's words are read.
    for data, state in (
        ("votu\tdramv_state\teggnog_state\nv1\tnot_run\tnot_run\n", "unavailable"),
        ("votu\tdramv_state\teggnog_state\nv1\tno_hits\tnot_run\n", "no_hits"),
        ("votu\tdramv_state\teggnog_state\tdramv_ko_ids\nv1\tprovided\tnot_run\t\n", "no_hits"),
    ):
        master.write_text(data)
        r = subprocess.run(command, capture_output=True, text=True)
        assert r.returncode == 0, r.stderr
        assert json.loads((out / "kegg_aggregation_manifest.json").read_text())["state"] == state
        assert len((out / "kegg_pathway_tpm.tsv").read_text().splitlines()) == 1
