"""The unprefixed abundance matrices carry the run's default policy; each policy has its own folder (B4-D5).

Until B4-D5 the unprefixed `results/viral_abundance/votu_*.tsv` were always breadth_filtered while the
default policy (CoverM `primary` since B3-D3) was under `coverm_primary/`, so a reader of the unprefixed
files got a method the run's consumers did not use. Now every policy writes its own folder
(`breadth_filtered/`, `coverm_primary/`, `coverm_strict/`), which the workflow's consumers read, and the
job `publish_viral_abundance_default` copies the default policy's tables to the unprefixed names, with a
status.json that names the policy. Tools that read a finished run (`audit`, `compare`, `acceptance.py`,
`methods`, `export`) read each policy from its folder, a run of an earlier release (breadth_filtered at the
unprefixed names) included, and a run whose configuration names no default policy as breadth_filtered.

The pipeline tests run the summary and copy jobs exactly as a dry run of the plan prints them, on
hand-written mapping and CoverM profile tables (BWA, samtools and CoverM do not run here), and the two
policies get different numbers so that reading the wrong folder fails.
"""

from __future__ import annotations

import importlib.util
import json
import shlex
import shutil
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from control import audit, sensitivity  # noqa: E402
from control.export import write_export  # noqa: E402
from control.products import record_products  # noqa: E402
from control.methods import write_methods  # noqa: E402

needs_snakemake = pytest.mark.skipif(shutil.which("snakemake") is None, reason="Snakemake is not installed")


def load(name, relative):
    spec = importlib.util.spec_from_file_location(name, ROOT / relative)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


acceptance = load("b4d5_acceptance", "scripts/acceptance.py")
acceptance_tests = load("b4d5_acceptance_fixture", "tests/test_acceptance.py")
methods_tests = load("b4d5_methods_fixture", "tests/test_methods.py")

SAMPLES = ("S1", "S2")
LENGTHS = {"v1": 1000, "v2": 2000}
COVERAGE_HEADER = "#rname\tstartpos\tendpos\tnumreads\tcovbases\tcoverage\tmeandepth\tmeanbaseq\tmeanmapq"
# breadth_filtered input: sample -> vOTU -> (primary reads, samtools breadth percent, mean depth).
MAPPING = {
    "S1": {"v1": (100, 95.0, 3.5), "v2": (50, 92.0, 1.25)},
    "S2": {"v1": (10, 50.0, 0.5), "v2": (40, 100.0, 7.0)},
}
# CoverM primary input: sample -> vOTU -> (read count, TPM, RPKM, mean, covered fraction).
COVERM = {
    "S1": {"v1": (90, 700000, 3.0, 2.0, 0.9), "v2": (45, 300000, 1.0, 1.0, 0.8)},
    "S2": {"v1": (9, 400000, 1.5, 0.4, 0.5), "v2": (38, 600000, 2.0, 6.0, 1.0)},
}
COPIED = (
    "votu_counts_breadth_filtered.tsv",
    "votu_tpm.tsv",
    "votu_rpkm.tsv",
    "votu_mean_depth.tsv",
    "sample_mapping_summary.tsv",
)
RULES = ("summarize_viral_abundance", "summarize_viral_coverm", "publish_viral_abundance_default")


def project(root: Path, parameters: dict | None) -> Path:
    root.mkdir(parents=True, exist_ok=True)
    (root / "samples.tsv").write_text("sample\tread1\tread2\nS1\tr1.fq\tr2.fq\nS2\ts1.fq\ts2.fq\n")
    for name in ("r1.fq", "r2.fq", "s1.fq", "s2.fq"):
        (root / name).write_text("@read\nACGT\n+\nIIII\n")
    (root / "catalog.fna").write_text(
        "".join(f">{n}\n{'ACGT' * (length // 4)}\n" for n, length in LENGTHS.items())
    )
    module = {"enabled": True} | ({"parameters": parameters} if parameters is not None else {})
    config = {
        "schema_version": 1,
        "project": {"id": "fixture", "root": str(root)},
        "assay": "metagenome",
        "samples": "samples.tsv",
        "run": {"directory": "runs/a"},
        "inputs": {"viral_catalog": "catalog.fna"},
        "modules": {"viral_abundance": module},
    }
    path = root / "config.yaml"
    path.write_text(yaml.safe_dump(config))
    return path


def write_mapping_inputs(run: Path) -> None:
    """What viral_read_mapping and viral_coverm_profiles leave for the summary jobs."""
    for sample in SAMPLES:
        folder = run / "results/viral_abundance/mapping" / sample
        folder.mkdir(parents=True)
        rows = MAPPING[sample]
        idx = [f"{n}\t{LENGTHS[n]}\t{rows[n][0]}\t0" for n in LENGTHS] + ["*\t0\t0\t3"]
        (folder / "idxstats.tsv").write_text("\n".join(idx) + "\n")
        cov = [COVERAGE_HEADER] + [
            f"{n}\t1\t{LENGTHS[n]}\t{rows[n][0]}\t0\t{rows[n][1]}\t{rows[n][2]}\t30\t60" for n in LENGTHS
        ]
        (folder / "coverage.tsv").write_text("\n".join(cov) + "\n")
        (folder / "status.json").write_text(json.dumps({"state": "succeeded", "counted_records": "primary"}))
        profiles = run / "work/viral_abundance/profiles"
        profiles.mkdir(parents=True, exist_ok=True)
        lines = ["Contig\tx Read Count\tx TPM\tx RPKM\tx Mean\tx Covered Fraction"]
        lines += ["\t".join(map(str, (n, *COVERM[sample][n]))) for n in LENGTHS]
        (profiles / f"{sample}.primary.coverm.tsv").write_text("\n".join(lines) + "\n")


def planned_commands(config: Path, root: Path) -> dict[str, str]:
    """Shell commands of the summary and copy jobs, as `snakemake --dry-run --printshellcmds` prints them."""
    result = subprocess.run(
        [
            shutil.which("snakemake"),
            "-s",
            str(ROOT / "workflow/Snakefile"),
            "--configfile",
            str(config),
            "--directory",
            str(root / "runs/a"),
            "--runtime-source-cache-path",
            str(root / "cache"),
            "--cores",
            "1",
            "--dry-run",
            "--printshellcmds",
        ],
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    commands = {}
    for rule in RULES:
        if f"rule {rule}:" not in result.stdout:
            continue
        block = result.stdout.split(f"rule {rule}:")[1].split("\n\n")[0]
        [line] = [line for line in block.splitlines() if line.startswith("Shell command: ")]
        commands[rule] = line.removeprefix("Shell command: ")
    return commands


def run_planned(root: Path, parameters: dict | None) -> tuple[Path, dict[str, str]]:
    """Plan the module, then run its summary and copy jobs in plan order on the fixture inputs."""
    config = project(root, parameters)
    commands = planned_commands(config, root)
    run = root / "runs/a"
    write_mapping_inputs(run)
    (run / "logs/viral_abundance/shared").mkdir(parents=True, exist_ok=True)
    for rule in RULES:
        if rule in commands:
            assert commands[rule].startswith("python ")
            command = shlex.quote(sys.executable) + commands[rule].removeprefix("python")
            done = subprocess.run(["bash", "-c", command], capture_output=True, text=True)
            assert done.returncode == 0, (rule, done.stderr, list((run / "logs").rglob("*.log")))
    return run, commands


def read(path: Path) -> bytes:
    return path.read_bytes()


@needs_snakemake
def test_default_primary_copies_coverm_primary_to_the_unprefixed_names_and_keeps_both_folders(tmp_path):
    run, commands = run_planned(tmp_path, None)  # the template: default_policy primary
    assert set(commands) == set(RULES)
    abundance = run / "results/viral_abundance"
    for folder, breadth in (("breadth_filtered", "percent"), ("coverm_primary", "fraction")):
        for name in (*COPIED, f"votu_reference_breadth_{breadth}.tsv", "status.json"):
            assert (abundance / folder / name).is_file(), (folder, name)
    assert (abundance / "breadth_filtered/unfiltered/votu_raw_mapped_reads.tsv").is_file()
    for name in (*COPIED, "votu_reference_breadth_fraction.tsv"):
        assert read(abundance / name) == read(abundance / "coverm_primary" / name), name
        assert not (abundance / name).is_symlink()
    assert read(abundance / "votu_tpm.tsv") != read(abundance / "breadth_filtered/votu_tpm.tsv")
    assert not (abundance / "votu_reference_breadth_percent.tsv").exists()
    assert not (abundance / "unfiltered").exists()
    status = json.loads((abundance / "status.json").read_text())
    # The public state word (lib/states.py) of the source record's "succeeded".
    assert (status["state"], status["default_policy"], status["source"]) == (
        "completed",
        "primary",
        "coverm_primary/",
    )
    # The workflow's consumers read the policy's folder, not the copies.
    assert "--tables" in commands["publish_viral_abundance_default"]
    assert "breadth_filtered.py" in commands["summarize_viral_abundance"]
    assert "--output " + str(abundance / "breadth_filtered") in commands["summarize_viral_abundance"]


@needs_snakemake
@pytest.mark.parametrize("coverm", [["primary"], []], ids=["with_coverm", "without_coverm"])
def test_default_breadth_filtered_copies_breadth_filtered(tmp_path, coverm):
    run, commands = run_planned(tmp_path, {"default_policy": "breadth_filtered", "coverm_policies": coverm})
    assert ("summarize_viral_coverm" in commands) == bool(coverm)
    abundance = run / "results/viral_abundance"
    for name in (*COPIED, "votu_reference_breadth_percent.tsv"):
        assert read(abundance / name) == read(abundance / "breadth_filtered" / name), name
    assert (abundance / "coverm_primary").is_dir() == bool(coverm)
    status = json.loads((abundance / "status.json").read_text())
    assert (status["default_policy"], status["source"]) == ("breadth_filtered", "breadth_filtered/")


def test_the_copy_refuses_tables_of_another_policy(tmp_path):
    publish = load("b4d5_publish", "workflow/scripts/abundance/publish_default.py")
    folder = tmp_path / "breadth_filtered"
    folder.mkdir()
    (folder / "votu_tpm.tsv").write_text("vOTU\tS1\nv1\t1\n")
    (folder / "status.json").write_text(json.dumps({"state": "succeeded"}))
    with pytest.raises(ValueError, match="coverm_primary"):
        publish.publish("primary", [folder / "votu_tpm.tsv"], folder / "status.json", tmp_path)


# ---------------------------------------------------------------- finished runs read by the tools


def record(run: Path, parameters: dict) -> None:
    """The run's identity, latest attempt and the effective configuration it recorded."""
    attempt = run / "provenance/attempts/a1"
    attempt.mkdir(parents=True, exist_ok=True)
    (attempt / "record.json").write_text(
        json.dumps({"attempt": "a1", "state": "succeeded", "started": "2026-11-19T00:00:00Z"})
    )
    (run / "provenance/latest-attempt.json").write_text(json.dumps({"attempt": "a1"}))
    identity = {"assay": "metagenome", "samples": {s: {} for s in SAMPLES}}
    (run / "provenance/run.json").write_text(
        json.dumps({"identity": "f" * 64, "scientific_identity": identity})
    )
    effective = {"modules": {"viral_abundance": {"enabled": True, "parameters": parameters}}}
    (attempt / "effective-config.json").write_text(json.dumps(effective))


def flags(run: Path) -> None:
    table = run / "results/contamination_flags/votu_flags.tsv"
    table.parent.mkdir(parents=True, exist_ok=True)
    table.write_text("votu\tlikely_bacterial\tplasmid_like\nv1\ttrue\tfalse\nv2\tfalse\tfalse\n")
    for sample, reads in (("S1", 1000), ("S2", 2000)):
        fastp = run / f"results/qc/{sample}/fastp.json"
        fastp.parent.mkdir(parents=True, exist_ok=True)
        fastp.write_text(json.dumps({"summary": {"after_filtering": {"total_reads": reads}}}))


def findings(run: Path) -> dict:
    return {finding.id: finding.evidence for finding in audit.audit(run, ROOT)}


@needs_snakemake
def test_tools_read_a_primary_default_run_with_per_policy_folders(tmp_path):
    run, _ = run_planned(tmp_path / "p", None)
    record(run, yaml.safe_load((ROOT / "modules/viral_abundance/config.yaml").read_text()))
    flags(run)
    evidence = findings(run)
    shares = evidence["non_viral_votus"]
    # v1's CoverM primary TPM share: S1 700000 of 1e6; S2 0 (below the breadth rule).
    assert shares["tpm_share_of_flagged_by_sample"] == {"S1": 0.7, "S2": 0.0}
    assert shares["tpm_source"] == "results/viral_abundance/coverm_primary/votu_tpm.tsv"
    # Reads mapped to the catalog: breadth_filtered's summary, now in its folder (the unprefixed summary
    # is CoverM's and has no raw_mapped_reads_to_catalog). S1 150 of 1000, S2 50 of 2000 reads.
    proportions = evidence["read_proportion"]
    assert proportions["source"] == "results/viral_abundance/breadth_filtered/sample_mapping_summary.tsv"
    assert proportions["mapped_read_proportion_by_sample"] == {"S1": 0.15, "S2": 0.025}
    out = tmp_path / "export"
    record_products(SimpleNamespace(run=run), [run / "results"])  # receipts, as a finished attempt records
    write_export(run, out, ROOT)
    manifest = (out / "supplementary/manifest.tsv").read_text()
    for folder in ("", "coverm_primary/", "breadth_filtered/"):
        assert f"\tresults/viral_abundance/{folder}votu_tpm.tsv\t" in manifest, folder


def breadth_run(root: Path, parameters: dict, split: bool) -> Path:
    """A finished breadth_filtered run: with per-policy folders (B4-D5 on, where the unprefixed names hold
    a copy, given other numbers here to show which file is read) or of an earlier release."""
    run = root / "run"
    record(run, parameters)
    flags(run)
    # An imported catalog: compare matches vOTUs by these representative sequences (audit V55).
    catalog = root / "catalog.fna"
    catalog.write_text(">v1\nACGTACGTAAAA\n>v2\nGGGGCCCCTTTT\n")
    effective_path = run / "provenance/attempts/a1/effective-config.json"
    effective = json.loads(effective_path.read_text())
    effective_path.write_text(json.dumps({**effective, "inputs": {"viral_catalog": str(catalog)}}))
    abundance = run / "results/viral_abundance"
    own = abundance / "breadth_filtered" if split else abundance
    own.mkdir(parents=True, exist_ok=True)
    (own / "votu_tpm.tsv").write_text("vOTU\tS1\tS2\nv1\t250000\t0\nv2\t750000\t1000000\n")
    (own / "votu_counts_breadth_filtered.tsv").write_text("vOTU\tS1\tS2\nv1\t5\t0\nv2\t15\t20\n")
    (own / "votu_rpkm.tsv").write_text("vOTU\tS1\tS2\nv1\t2\t0\nv2\t3\t4\n")
    (own / "sample_mapping_summary.tsv").write_text(
        "sample_id\traw_mapped_reads_to_catalog\tretained_votu\nS1\t100\t2\nS2\t40\t1\n"
    )
    (own / "status.json").write_text(json.dumps({"state": "succeeded", "policy": "breadth_filtered"}))
    if split:
        (abundance / "votu_tpm.tsv").write_text("vOTU\tS1\tS2\nv1\t1\t1\n")
        (abundance / "status.json").write_text(
            json.dumps(
                {"state": "succeeded", "default_policy": "breadth_filtered", "source": "breadth_filtered/"}
            )
        )
    return run


NO_DEFAULT = {"protocol": "bwa_samtools_breadth_filtered", "coverm_policies": []}
BREADTH = {"default_policy": "breadth_filtered", "coverm_policies": []}


@pytest.mark.parametrize(
    "parameters,split,folder",
    [
        (NO_DEFAULT, False, "results/viral_abundance"),
        ({}, False, "results/viral_abundance"),
        (BREADTH, True, "results/viral_abundance/breadth_filtered"),
    ],
    ids=["no_default_earlier_release", "nothing_recorded_earlier_release", "breadth_filtered_folder"],
)
def test_audit_compare_and_acceptance_read_breadth_filtered(tmp_path, parameters, split, folder):
    run = breadth_run(tmp_path / "a", parameters, split)
    evidence = findings(run)
    shares = evidence["non_viral_votus"]
    assert shares["tpm_share_of_flagged_by_sample"] == {"S1": 0.25, "S2": 0.0}
    assert (shares["tpm_source"], shares["tpm_policy"]) == (f"{folder}/votu_tpm.tsv", "breadth_filtered")
    assert evidence["read_proportion"]["source"] == f"{folder}/sample_mapping_summary.tsv"
    other = breadth_run(tmp_path / "b", BREADTH, True)
    result = sensitivity.compare_runs(run, other)
    assert result["abundance_policy"] == ["breadth_filtered", "breadth_filtered"]
    assert result["votus"] == [2, 2] and result["retained_votu_by_sample"][0] == {"S1": 2, "S2": 1}
    accepted = acceptance_tests.fake_run(tmp_path / "accept")
    record(accepted, parameters)
    abundance = accepted / "results/viral_abundance"
    if split:  # the run's own matrix moves into its folder; other numbers at the unprefixed name
        (abundance / "breadth_filtered").mkdir()
        (abundance / "votu_tpm.tsv").rename(abundance / "breadth_filtered/votu_tpm.tsv")
        (abundance / "votu_tpm.tsv").write_text("votu\tS1\tS2\nv9\t1\t1\n")
    checks = [c for c in acceptance.build_report(accepted)["checks"] if c["module"] == "viral_abundance"]
    [tpm] = [c for c in checks if c["check"] == "tpm_sums_and_zero_counts"]
    assert tpm["state"] == "PASS", tpm
    assert tpm["detail"].startswith(f"{folder}/votu_tpm.tsv (policy breadth_filtered; each sample 1e6 or 0)")


# ---------------------------------------------------------------- methods of earlier runs (B4-D16 item 7)


def methods_run(tmp_path: Path, parameters: dict, status: dict | None, split: bool = False) -> str:
    """The methods draft of a run that recorded ``parameters`` and the breadth_filtered ``status``."""
    run = methods_tests.fake_run(tmp_path, enable_all=False)
    path = run / "provenance/attempts/a1/effective-config.json"
    effective = json.loads(path.read_text())
    effective["modules"]["viral_abundance"] = {"enabled": True, "parameters": parameters}
    path.write_text(json.dumps(effective))
    if status is not None:
        folder = run / "results/viral_abundance" / ("breadth_filtered" if split else "")
        folder.mkdir(parents=True, exist_ok=True)
        (folder / "status.json").write_text(json.dumps(status))
    methods, _, _ = write_methods(run, tmp_path / "out", ROOT)
    text = methods.read_text()
    return text.split("**viral_abundance.** ")[1].split("\n")[0]


PRIMARY_SETTINGS = {"identity_percent": 90, "aligned_percent": 75, "mapq": 0, "breadth_fraction": 0.75}
FLOOR = {"min_reference_coverage_percent": 90}


def test_methods_of_a_run_without_a_recorded_default_describe_breadth_filtered_and_its_counting(tmp_path):
    # A breadth_filtered run of a release before the audit V04 fix: idxstats counted every mapped record.
    parameters = {
        "protocol": "bwa_samtools_breadth_filtered",
        "breadth_filtered": FLOOR,
        "coverm_policies": [],
    }
    text = methods_run(tmp_path, parameters, {"state": "succeeded", "policy": "breadth_filtered"})
    assert "samtools idxstats, which counts every mapped alignment record" in text
    assert "secondary and supplementary alignments were not used" not in text
    assert (
        "Downstream analyses used the breadth_filtered policy" in text and "names no default policy" in text
    )
    assert "CoverM" not in text


def test_methods_of_a_batch3_run_describe_primary_alignments_and_coverm_primary(tmp_path):
    parameters = {
        "protocol": "bwa_samtools_breadth_filtered",
        "default_policy": "primary",
        "breadth_filtered": FLOOR,
        "coverm_policies": ["primary"],
        "primary": PRIMARY_SETTINGS,
    }
    status = {"state": "succeeded", "policy": "breadth_filtered", "counted_records": "primary"}
    text = methods_run(tmp_path, parameters, status)  # layout before B4-D5: status at the unprefixed name
    assert "secondary and supplementary alignments were not used" in text
    assert "Downstream analyses used the primary policy" in text and "idxstats" not in text
    split = methods_run(tmp_path / "split", parameters, status, split=True)
    assert split == text


def test_methods_of_an_earlier_coverm_run_with_all_mapped_breadth_counts(tmp_path):
    # Default breadth_filtered with CoverM primary listed, before the V04 fix.
    parameters = {
        "protocol": "bwa_samtools_breadth_filtered",
        "default_policy": "breadth_filtered",
        "breadth_filtered": FLOOR,
        "coverm_policies": ["primary"],
        "primary": PRIMARY_SETTINGS,
    }
    text = methods_run(tmp_path, parameters, {"state": "succeeded", "policy": "breadth_filtered"})
    assert "CoverM counted each read once, through its primary alignment" in text
    assert "counts every mapped alignment record" in text
    assert "Downstream analyses used the breadth_filtered policy unless stated otherwise." in text


def test_methods_say_what_they_cannot_tell(tmp_path):
    parameters = {
        "protocol": "bwa_samtools_breadth_filtered",
        "breadth_filtered": FLOOR,
        "coverm_policies": [],
    }
    text = methods_run(tmp_path, parameters, None)
    assert "The run's records do not say which alignment records these counts used" in text
    old = {"protocol": "bwa_coverm_primary_strict", "primary": PRIMARY_SETTINGS}
    text = methods_run(tmp_path / "old", old, None)
    assert "bwa_coverm_primary_strict of a ViroStack release before abundance policies" in text
    assert "breadth_filtered" not in text
