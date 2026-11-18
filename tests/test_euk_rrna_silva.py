"""euk_rrna: chunked SILVA search (split/merge), per-sequence LCA and the barrnap count check."""

import gzip
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow/scripts"))
from euk_rrna import barrnap_check, silva  # noqa: E402

SNAKEMAKE = shutil.which("snakemake")
TAXONOMY = {
    "s1": "Bacteria;Proteobacteria;Gammaproteobacteria;Escherichia;",
    "s2": "Bacteria;Proteobacteria;Betaproteobacteria;Neisseria;",
    "s3": "Eukaryota;Amoebozoa;Discosea;Acanthamoeba castellanii;",
    "s4": "Eukaryota;Amoebozoa;Discosea;Acanthamoeba polyphaga;",
    "s5": "Eukaryota;Fungi;Ascomycota;Aspergillus;",
    "s6": "Archaea;Euryarchaeota;",
}


def write_fasta(path, records):
    path.write_text("".join(f">{name}\n{sequence}\n" for name, sequence in records))


def stub_blast(records):
    """Deterministic per-query stand-in for blastn: each query gets 1 + len(seq) % 3 hit rows."""
    rows = []
    for name, sequence in records:
        for rank in range(1 + len(sequence) % 3):
            rows.append(
                f"{name}\ts{rank + 1}\t99.0\t{len(sequence)}\t{len(sequence)}\t1500\t1e-50\t{900 - rank}"
                f"\t1\t{len(sequence)}"
            )
    return rows


def queries(count):
    return [(f"sample{i % 3}|c{i}:0-{100 + i}(+)", "ACGT" * (5 + i)) for i in range(count)]


@pytest.mark.parametrize("total,chunks", [(10, 3), (3, 5), (0, 4), (7, 1), (8, 8)])
def test_chunk_and_merge_equal_a_single_run(tmp_path, total, chunks):
    records = queries(total)
    query = tmp_path / "query.fa"
    write_fasta(query, records)
    outputs = [tmp_path / f"chunks/query_{index:04d}.fa" for index in range(chunks)]
    sizes = silva.split_query(query, outputs)
    assert len(sizes) == chunks and sum(sizes) == total and max(sizes) - min(sizes) <= 1
    chunk_hits = []
    rebuilt = []
    for index, path in enumerate(outputs):
        chunk_records = silva.read_records(path)
        rebuilt.extend(chunk_records)
        hits = tmp_path / f"chunks/hits_{index:04d}.tsv"
        hits.write_text("".join(row + "\n" for row in stub_blast(chunk_records)))
        chunk_hits.append(hits)
    assert rebuilt == records
    merged = tmp_path / "merged.tsv"
    assert silva.merge_hits(chunk_hits, merged) == len(stub_blast(records))
    expected = "".join(row + "\n" for row in stub_blast(records))
    assert merged.read_text() == expected


def test_merge_rejects_a_truncated_hit_row(tmp_path):
    hits = tmp_path / "hits.tsv"
    hits.write_text("q\ts1\t99.0\t100\n")
    with pytest.raises(ValueError, match="truncated"):
        silva.merge_hits([hits], tmp_path / "out.tsv")


def hit(query, subject, bitscore, length=1000, qlen=1000, pident=99.0):
    return {
        "query": query,
        "subject": subject,
        "pident": pident,
        "length": length,
        "qlen": qlen,
        "bitscore": bitscore,
        "query_span": length,
    }


def lca_rows(hits, queries_, **thresholds):
    options = {"bitscore_fraction": 0.98, "min_query_coverage": 0.5, "max_target_seqs": 10, **thresholds}
    return {row["query_id"]: row for row in silva.classify(queries_, hits, TAXONOMY, **options)}


def test_lca_on_hand_made_hits():
    queries_ = {"a|q1": 1000, "a|q2": 1000, "b|q3": 1000, "b|q4": 1000, "b|q5": 1000, "b|q6": 1000}
    hits = [
        # q1: two Acanthamoeba species within 2% of the best -> LCA at genus-level parent, the
        # Fungi hit scores below 0.98 * best and does not count.
        hit("a|q1", "s3", 1000.0, pident=99.5),
        hit("a|q1", "s4", 990.0, pident=99.0),
        hit("a|q1", "s5", 900.0),
        # q2: bacterial hits that diverge at rank 3.
        hit("a|q2", "s1", 800.0),
        hit("a|q2", "s2", 790.0),
        # q3: the best hit alone is below 50% coverage, so only the weaker covering hit counts.
        hit("b|q3", "s5", 2000.0, length=400),
        hit("b|q3", "s3", 500.0, length=600),
        # q4: eukaryote and archaeon tie -> no shared domain.
        hit("b|q4", "s3", 700.0),
        hit("b|q4", "s6", 700.0),
        # q5: only a low-coverage hit -> no counting hit.
        hit("b|q5", "s5", 300.0, length=100),
    ]
    rows = lca_rows(hits, queries_)
    q1 = rows["a|q1"]
    assert q1["lca"] == "Eukaryota;Amoebozoa;Discosea" and q1["n_hits_used"] == 2
    assert (q1["domain"], q1["level2"], q1["level3"], q1["level4"]) == (
        "Eukaryota",
        "Amoebozoa",
        "Discosea",
        "NA",
    )
    assert (q1["best_pident"], q1["best_bitscore"], q1["state"], q1["sample"]) == (
        "99.5",
        "1000",
        "assigned",
        "a",
    )
    q2 = rows["a|q2"]
    assert q2["lca"] == "Bacteria;Proteobacteria" and q2["domain"] == "Bacteria" and q2["n_hits_used"] == 2
    q3 = rows["b|q3"]
    assert q3["lca"] == "Eukaryota;Amoebozoa;Discosea;Acanthamoeba castellanii" and q3["n_hits_used"] == 1
    q4 = rows["b|q4"]
    assert (q4["lca"], q4["domain"], q4["state"]) == ("", "unresolved", "unresolved")
    for query in ("b|q5", "b|q6"):
        assert (rows[query]["domain"], rows[query]["state"], rows[query]["n_hits_used"]) == (
            "no_hit",
            "no_hit",
            0,
        )
    assert list(rows) == list(queries_)


def test_lca_thresholds_come_from_the_arguments():
    queries_ = {"a|q": 1000}
    hits = [hit("a|q", "s3", 1000.0), hit("a|q", "s5", 900.0)]
    assert lca_rows(hits, queries_, bitscore_fraction=0.98)["a|q"]["lca"].startswith("Eukaryota;Amoebozoa")
    assert lca_rows(hits, queries_, bitscore_fraction=0.85)["a|q"]["lca"] == "Eukaryota"
    assert (
        lca_rows([hit("a|q", "s3", 1.0, length=600)], queries_, min_query_coverage=0.7)["a|q"]["state"]
        == "no_hit"
    )


def test_lca_errors_are_not_silent():
    with pytest.raises(ValueError, match="unknown query"):
        silva.classify({"a|q": 10}, [hit("a|x", "s1", 5.0)], TAXONOMY, 0.98, 0.5, 10)
    with pytest.raises(ValueError, match="missing from the SILVA taxonomy"):
        silva.classify({"a|q": 10}, [hit("a|q", "s99", 5.0)], TAXONOMY, 0.98, 0.5, 10)


def test_lca_command_line_writes_one_row_per_sequence(tmp_path):
    write_fasta(tmp_path / "query.fa", [("a|q1", "A" * 1000), ("a|q2", "C" * 800)])
    (tmp_path / "hits.tsv").write_text("a|q1\ts3\t99.0\t990\t1000\t1500\t1e-50\t1000\t1\t990\n")
    with gzip.open(tmp_path / "tax.tsv.gz", "wt") as handle:
        handle.write("".join(f"{key}\tACC{key}\t{value}\n" for key, value in TAXONOMY.items()))
    command = [
        sys.executable,
        str(ROOT / "workflow/scripts/euk_rrna/silva.py"),
        "lca",
        "--query",
        str(tmp_path / "query.fa"),
        "--hits",
        str(tmp_path / "hits.tsv"),
        "--taxonomy",
        str(tmp_path / "tax.tsv.gz"),
        "--bitscore-fraction",
        "0.98",
        "--min-query-coverage",
        "0.5",
        "--max-target-seqs",
        "10",
        "--output",
        str(tmp_path / "lca.tsv"),
    ]
    result = subprocess.run(command, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    lines = (tmp_path / "lca.tsv").read_text().splitlines()
    assert lines[0].split("\t") == silva.LCA_FIELDS
    assert [line.split("\t")[0] for line in lines[1:]] == ["a|q1", "a|q2"]
    assert lines[1].split("\t")[7] == "Eukaryota" and lines[2].split("\t")[7] == "no_hit"


GFF = "##gff-version 3\nc1\tbarrnap\trRNA\t1\t100\t1e-5\t+\t.\tName=18S_rRNA;product=18S\n"


def test_barrnap_count_matches(tmp_path):
    gff, fasta = tmp_path / "x.gff", tmp_path / "x.fa"
    gff.write_text(GFF)
    fasta.write_text(">c1:0-100(+)\nACGT\n")
    assert barrnap_check.check(gff, fasta) == 1


def test_barrnap_truncated_fasta_fails_with_clear_message(tmp_path):
    gff, fasta = tmp_path / "x.gff", tmp_path / "x.fa"
    gff.write_text(GFF + GFF.splitlines()[1] + "\n")
    fasta.write_text(">c1:0-100(+)\nACGT\n")
    with pytest.raises(ValueError, match="2 features but FASTA has 1 sequences.*truncated write"):
        barrnap_check.check(gff, fasta)
    command = [sys.executable, str(ROOT / "workflow/scripts/euk_rrna/barrnap_check.py")]
    result = subprocess.run(
        [*command, "--gff", str(gff), "--fasta", str(fasta)], capture_output=True, text=True
    )
    assert result.returncode != 0 and "truncated write" in result.stderr


def test_barrnap_missing_fasta_is_empty_only_without_features(tmp_path):
    gff, fasta = tmp_path / "x.gff", tmp_path / "x.fa"
    gff.write_text("##gff-version 3\n")
    assert barrnap_check.check(gff, fasta) == 0 and fasta.read_text() == ""
    fasta.unlink()
    gff.write_text(GFF)
    with pytest.raises(ValueError, match="did not create"):
        barrnap_check.check(gff, fasta)


def dry_run(tmp_path, parameters):
    (tmp_path / "samples.tsv").write_text("sample\tcontigs\ns\tcontigs.fa\n")
    (tmp_path / "contigs.fa").write_text(">c\nACGT\n")
    (tmp_path / "silva.fasta.gz").write_bytes(b"fixture")
    (tmp_path / "db.yaml").write_text(
        yaml.safe_dump({"silva_ssu": {"path": "silva.fasta.gz", "version": "fixture"}})
    )
    config = {
        "schema_version": 1,
        "project": {"id": "fixture", "root": str(tmp_path)},
        "assay": "metagenome",
        "samples": "samples.tsv",
        "run": {"directory": "runs/one"},
        "databases": "db.yaml",
        "modules": {"euk_rrna": {"enabled": True, "parameters": parameters}},
    }
    (tmp_path / "config.yaml").write_text(yaml.safe_dump(config))
    command = [
        SNAKEMAKE,
        "-s",
        str(ROOT / "workflow/Snakefile"),
        "--configfile",
        str(tmp_path / "config.yaml"),
        "--directory",
        str(tmp_path),
        "--runtime-source-cache-path",
        str(tmp_path / "cache"),
        "--cores",
        "4",
        "--dry-run",
        "--printshellcmds",
        "--rerun-triggers",
        "mtime",
    ]
    return subprocess.run(command, capture_output=True, text=True, timeout=120)


@pytest.mark.skipif(not SNAKEMAKE, reason="Snakemake unavailable")
def test_dag_scatters_single_thread_chunks_and_gathers(tmp_path):
    result = dry_run(tmp_path, {"classify": True, "silva_chunks": 5})
    assert result.returncode == 0, result.stdout + result.stderr
    out = result.stdout
    assert len(re.findall(r"^rule euk_rrna_silva_chunk:", out, flags=re.M)) == 5
    for rule in ("split", "merge", "lca", "database", "query"):
        assert f"rule euk_rrna_silva_{rule}:" in out
    assert "euk18S_lca.tsv" in out and "euk18S_vs_silva.tsv" in out
    assert "-num_threads 1" in out and "-num_threads 16" not in out
    assert "blastn -task megablast" in out and "-evalue 1e-20 -max_target_seqs 10" in out
    assert "--bitscore-fraction 0.98" in out and "--min-query-coverage 0.5" in out
    assert "barrnap_check.py" in out


@pytest.mark.skipif(not SNAKEMAKE, reason="Snakemake unavailable")
def test_dag_rejects_a_bad_chunk_count_and_skips_search_without_classify(tmp_path):
    result = dry_run(tmp_path, {"classify": True, "silva_chunks": 0})
    assert result.returncode != 0 and "euk_rrna.silva_chunks" in result.stdout + result.stderr
    result = dry_run(tmp_path, {"classify": False})
    assert result.returncode == 0, result.stdout + result.stderr
    assert "euk_rrna_silva_chunk" not in result.stdout and "rule euk_rrna_extract:" in result.stdout
