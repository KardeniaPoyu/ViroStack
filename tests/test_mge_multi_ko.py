"""MGE evidence reads every KO of a multi-KO DRAM-v cell (goal audit-batch5 A5, follow-up of V45).

`build_mge_evidence.classify()` compared the whole `ko_id` cell with the transposase KOs, so a gene whose
cell named two KOs (`K00001,K07483`) missed `mge_associated_ko`. It now reads the cell with
`lib/cells.ko_ids`, like the summary and the KEGG branch.
"""

import csv
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "workflow/scripts/evidence/build_mge_evidence.py"
HEADER = "scaffold\tgene_position\tstart_position\tend_position\tko_id\tkegg_hit\tpfam_hits\tis_transposon\n"
GENES = [
    ("v1", "1", "K00001,K07483"),  # a transposase KO second in a two-KO cell
    ("v2", "1", "K07483"),  # a single transposase KO (found before the fix too)
    ("v3", "1", "K00001"),  # no MGE KO
    ("v4", "1", "K07483;K14059"),
]


def read(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def test_each_ko_of_a_cell_is_compared(tmp_path):
    annotation = tmp_path / "annotations.tsv"
    annotation.write_text(HEADER + "".join(f"{v}\t{g}\t1\t300\t{ko}\thit\t\tfalse\n" for v, g, ko in GENES))
    abundance = tmp_path / "tpm.tsv"
    abundance.write_text("vOTU\tS1\n" + "".join(f"{v}\t1\n" for v, _, _ in GENES))
    out = tmp_path / "mge"
    command = [sys.executable, str(SCRIPT), "--annotation", str(annotation), "--abundance", str(abundance)]
    result = subprocess.run(command + ["--outdir", str(out)], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    genes = {row["votu"]: row for row in read(out / "mge_gene_evidence.tsv")}
    assert set(genes) == {"v1", "v2", "v4"}
    assert all(genes[v]["evidence_basis"] == "mge_associated_ko" for v in genes)
    assert genes["v1"]["ko_id"] == "K00001,K07483"  # the gene's own cell is kept as DRAM-v wrote it
    counts = {row["votu"]: row["mge_associated_ko_count"] for row in read(out / "mge_votu_summary.tsv")}
    assert counts == {"v1": "1", "v2": "1", "v4": "1"}
