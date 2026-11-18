"""IMG/VR best hit: coverage over every HSP of the best subject, overlaps counted once."""

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from tables.source_functions import best_imgvr_hits  # noqa: E402


def hsp(subject, pident, length, qstart, qend, sstart, send, bitscore, qlen=1000, slen=2000):
    return "\t".join(
        map(
            str,
            ["v1", subject, pident, length, 0, 0, qstart, qend, sstart, send, "1e-50", bitscore, qlen, slen],
        )
    )


def test_a_split_alignment_counts_all_its_hsps_once(tmp_path):
    # Before: the coverage of the best single HSP (0.5) failed an 85% coverage threshold.
    path = tmp_path / "votu_vs_imgvr.blastn.tsv"
    path.write_text(
        "\n".join(
            [
                hsp("UVIG_A|x", 98.0, 500, 1, 500, 1, 500, 900),
                hsp("UVIG_A|x", 96.0, 450, 451, 900, 501, 950, 800),  # overlaps the first by 50 bp
                hsp("UVIG_B|y", 99.0, 300, 1, 300, 1, 300, 500),  # another subject: not added
            ]
        )
        + "\n"
    )
    hit = best_imgvr_hits(path)["v1"]
    assert hit["imgvr_uvig"] == "UVIG_A"
    assert hit["imgvr_qcov"] == 0.9  # 1..900 merged
    assert hit["imgvr_scov"] == 950 / 2000
    # Each query base once (audit V13): the second HSP adds 501..900; before, (98*500 + 96*450) / 950.
    assert round(hit["imgvr_pident"], 3) == round((98 * 500 + 96 * 400) / 900, 3)
    assert hit["imgvr_bitscore"] == 900
