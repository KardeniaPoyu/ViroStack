"""Source-equivalent synthetic checks for public catalogs and marker trees."""

import csv, hashlib, json, os, shutil, subprocess, sys
from pathlib import Path
import pytest, yaml

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "workflow/scripts/comparison"
SOURCE_COMPARISON = os.environ.get("VIROME_REFERENCE_COMPARISON_SCRIPT")
SOURCE_TREE = os.environ.get("VIROME_REFERENCE_TREE_SCRIPT")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def test_all_hsp_overlap_and_receipt_integrity(tmp_path):
    query = tmp_path / "query.fa"
    ref = tmp_path / "ref.fa"
    blast = tmp_path / "hits.tsv"
    manifest = tmp_path / "catalogs.tsv"
    query.write_text("".join(">" + i + "\n" + "A" * 100 + "\n" for i in ("q1", "q2", "q3")))
    ref.write_text(">r1\n" + "A" * 100 + "\n")
    rows = [("q1", "r1", 1, 50), ("q1", "r1", 51, 90), ("q2", "r1", 1, 50), ("q2", "r1", 41, 90)]
    blast.write_text(
        "".join(
            f"{q}\t{r}\t97\t{end-start+1}\t0\t0\t{start}\t{end}\t{start}\t{end}\t1e-20\t80\t100\t100\n"
            for q, r, start, end in rows
        )
    )
    manifest.write_text(
        "catalog\tversion\treference_fasta\tblast\tquery_sha256\treference_sha256\tsearch_evalue\tsearch_status\n"
        + f"public\tv1\t{ref}\t{blast}\t{sha(query)}\t{sha(ref)}\t1e-05\tcompleted\n"
    )
    out = tmp_path / "out"
    cmd = [
        sys.executable,
        str(SCRIPTS / "public_catalog.py"),
        "compare",
        "--query",
        str(query),
        "--catalogs",
        str(manifest),
        "--outdir",
        str(out),
    ]
    result = subprocess.run(cmd, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    audit = read(out / "public_catalog_pair_audit.tsv")
    assert [r["overlap"] for r in audit] == ["no", "yes"]
    assert [r["eligible"] for r in audit] == ["yes", "no"]
    overlap = read(out / "public_catalog_overlap.tsv")
    assert [r["status"] for r in overlap] == [
        "known_species_like_under_threshold",
        "related_below_threshold_or_overlap_review",
        "no_public_match_under_search_threshold",
    ]
    assert not (out / "novelty_upset_data.tsv").exists()
    if SOURCE_COMPARISON:
        source_out = tmp_path / "source_catalog"
        source_cmd = [
            sys.executable,
            SOURCE_COMPARISON,
            "compare",
            "--query",
            str(query),
            "--catalogs",
            str(manifest),
            "--outdir",
            str(source_out),
        ]
        source_run = subprocess.run(source_cmd, capture_output=True, text=True)
        assert source_run.returncode == 0, source_run.stderr
        for name in ("public_catalog_pair_audit.tsv", "public_catalog_overlap.tsv", "novelty_by_votu.tsv"):
            assert (source_out / name).read_bytes() == (out / name).read_bytes()
    ref.write_text(ref.read_text() + "\n")
    result = subprocess.run(cmd, capture_output=True, text=True)
    assert result.returncode != 0 and "receipt/hash mismatch" in result.stderr


def test_marker_tree_matches_source_with_stubbed_executables(tmp_path):
    protein = tmp_path / "proteins.fa"
    ref = tmp_path / "refs.fa"
    mapping = tmp_path / "mapping.tsv"
    quality = tmp_path / "quality.tsv"
    protein.write_text(">p1\n" + "A" * 40 + "\n")
    ref.write_text("".join(f">r{i}\n" + ("A" * 40) + "\n" for i in (1, 2, 3)))
    mapping.write_text("protein_id\tvotu\tfamily\thomology_status\np1\tv1\tfam\tcurated_homolog\n")
    quality.write_text("contig_id\tcheckv_quality\nv1\tComplete\n")
    binary = tmp_path / "bin"
    binary.mkdir()
    mafft = binary / "mafft"
    mafft.write_text(
        f'#!{sys.executable}\nimport sys,pathlib\nif "--version" in sys.argv: print("fixture",file=sys.stderr)\nelse: print(pathlib.Path(sys.argv[-1]).read_text(),end="")\n'
    )
    mafft.chmod(0o755)
    iqtree = binary / "iqtree2"
    iqtree.write_text(
        f'#!{sys.executable}\nimport sys,pathlib\nif "--version" in sys.argv: print("fixture")\nelse: pathlib.Path(sys.argv[sys.argv.index("-pre")+1]+".treefile").write_text("(Q0,R0,R1,R2);\\n")\n'
    )
    iqtree.chmod(0o755)
    scripts = [(SCRIPTS / "marker_tree.py", "target")]
    if SOURCE_TREE:
        scripts.append((Path(SOURCE_TREE), "source"))
    outputs = {}
    for script, name in scripts:
        out = tmp_path / name
        args = [
            sys.executable,
            str(script),
            "--proteins",
            str(protein),
            "--references",
            str(ref),
            "--mapping",
            str(mapping),
            "--quality",
            str(quality),
            "--family",
            "fam",
            "--reference-version",
            "fixture-v1",
            "--outdir",
            str(out),
        ]
        run = subprocess.run(
            args,
            capture_output=True,
            text=True,
            env=dict(os.environ, PATH=str(binary) + os.pathsep + os.environ["PATH"]),
        )
        assert run.returncode == 0, run.stderr
        outputs[name] = out
    target = outputs["target"]
    assert read(target / "tree_manifest.tsv")[0]["status"] == "tree_inferred"
    assert read(target / "selection.tsv")[0]["status"] == "selected"
    assert (target / "tree.treefile").read_text() == "(Q0,R0,R1,R2);\n"
    assert (
        json.loads((target / "provenance.json").read_text())["parameters"]["reference_version"]
        == "fixture-v1"
    )
    if "source" in outputs:
        for name in ("selection.tsv", "tips.tsv", "tree_manifest.tsv", "filtered.faa", "tree.treefile"):
            assert (outputs["source"] / name).read_bytes() == (target / name).read_bytes()


def test_independent_modules_build_declared_dag(tmp_path):
    command = shutil.which("snakemake")
    if not command:
        pytest.skip("Snakemake unavailable")
    for name, content in {
        "catalog.fa": ">v1\nACGT\n",
        "public.fa": ">r1\nACGT\n",
        "proteins.fa": ">v1_1\nAAAA\n",
        "refs.fa": ">ref\nAAAA\n",
        "quality.tsv": "contig_id\tcheckv_quality\nv1\tComplete\n",
        "mapping.tsv": "protein_id\tvotu\tfamily\thomology_status\nv1_1\tv1\tfam\tcurated_homolog\n",
    }.items():
        (tmp_path / name).write_text(content)
    config = {
        "schema_version": 1,
        "project": {"id": "fixture", "root": str(tmp_path)},
        "assay": "metagenome",
        "run": {"directory": "run"},
        "inputs": {"viral_catalog": "catalog.fa", "proteins": "proteins.fa"},
        "modules": {
            "reference_comparison": {
                "enabled": True,
                "parameters": {"catalogs": [{"id": "public", "version": "v1", "fasta": "public.fa"}]},
            },
            "marker_tree": {
                "enabled": True,
                "parameters": {
                    "quality_summary": "quality.tsv",
                    "families": [
                        {
                            "family": "fam",
                            "references": "refs.fa",
                            "mapping": "mapping.tsv",
                            "reference_version": "v1",
                        }
                    ],
                },
            },
        },
    }
    file = tmp_path / "config.yaml"
    file.write_text(yaml.safe_dump(config))

    def inspect():
        return subprocess.run(
            [
                command,
                "-s",
                str(ROOT / "workflow/Snakefile"),
                "--configfile",
                str(file),
                "--directory",
                str(tmp_path / "run"),
                "--runtime-source-cache-path",
                str(tmp_path / "cache"),
                "--cores",
                "1",
                "--rerun-triggers",
                "mtime",
                "--dry-run",
            ],
            capture_output=True,
            text=True,
        )

    result = inspect()
    assert result.returncode == 0, result.stdout + result.stderr
    for name in (
        "public_reference_search",
        "public_reference_manifest",
        "public_reference_comparison",
        "infer_marker_tree",
    ):
        assert f"rule {name}:" in result.stdout
    assert "rule predict_viral_genes:" not in result.stdout
    assert "rule assess_catalog_quality:" not in result.stdout
    del config["inputs"]["proteins"]
    file.write_text(yaml.safe_dump(config))
    result = inspect()
    assert result.returncode == 0, result.stdout + result.stderr
    assert "rule predict_viral_genes:" in result.stdout and "rule infer_marker_tree:" in result.stdout
    config["modules"]["marker_tree"]["enabled"] = False
    file.write_text(yaml.safe_dump(config))
    result = inspect()
    assert result.returncode == 0, result.stdout + result.stderr
    assert (
        "rule infer_marker_tree:" not in result.stdout
        and "rule public_reference_comparison:" in result.stdout
    )


def test_marker_tree_tells_iqtree_the_alignment_is_protein(tmp_path):
    """An all-A/C/G/T protein alignment would be auto-detected as DNA without an explicit type."""
    protein, ref = tmp_path / "proteins.fa", tmp_path / "refs.fa"
    mapping, quality = tmp_path / "mapping.tsv", tmp_path / "quality.tsv"
    protein.write_text(">p1\n" + "ACGT" * 10 + "\n")
    ref.write_text("".join(f">r{i}\n" + "ACGT" * 10 + "\n" for i in (1, 2, 3)))
    mapping.write_text("protein_id\tvotu\tfamily\thomology_status\np1\tv1\tfam\tcurated_homolog\n")
    quality.write_text("contig_id\tcheckv_quality\nv1\tComplete\n")
    binary = tmp_path / "bin"
    binary.mkdir()
    mafft = binary / "mafft"
    mafft.write_text(
        f"#!{sys.executable}\nimport sys,pathlib\n"
        'if "--version" in sys.argv: print("fixture",file=sys.stderr)\n'
        'else: print(pathlib.Path(sys.argv[-1]).read_text(),end="")\n'
    )
    mafft.chmod(0o755)
    argv_file = tmp_path / "iqtree.argv"
    iqtree = binary / "iqtree2"
    iqtree.write_text(
        f"#!{sys.executable}\nimport sys,pathlib\n"
        'if "--version" in sys.argv: print("fixture")\n'
        "else:\n"
        f'    pathlib.Path({str(argv_file)!r}).write_text("\\n".join(sys.argv[1:]))\n'
        '    pathlib.Path(sys.argv[sys.argv.index("-pre")+1]+".treefile").write_text("(Q0,R0,R1,R2);\\n")\n'
    )
    iqtree.chmod(0o755)
    args = [
        sys.executable,
        str(SCRIPTS / "marker_tree.py"),
        "--proteins", str(protein),
        "--references", str(ref),
        "--mapping", str(mapping),
        "--quality", str(quality),
        "--family", "fam",
        "--reference-version", "fixture-v1",
        "--outdir", str(tmp_path / "out"),
    ]  # fmt: skip
    env = dict(os.environ, PATH=str(binary) + os.pathsep + os.environ["PATH"])
    run = subprocess.run(args, capture_output=True, text=True, env=env)
    assert run.returncode == 0, run.stderr
    command = argv_file.read_text().split("\n")
    assert command[command.index("-st") + 1] == "AA"
    assert read(tmp_path / "out/tree_manifest.tsv")[0]["status"] == "tree_inferred"
