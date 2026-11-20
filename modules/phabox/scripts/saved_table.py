"""Read the original saved PhaBOX TSV columns and labels."""

import csv
from pathlib import Path

RANKS = ["realm", "kingdom", "phylum", "class", "order", "family", "genus"]


def parse_phabox_lineage(lineage):
    # PhaBOX: acellular root:Viruses;realm:Duplodnaviria;...;genus:Rauchvirus
    out = {r: "" for r in RANKS}
    if not lineage or lineage in {"-", "filtered", "no hits to database"}:
        return out
    mapping = {
        "realm": "realm",
        "kingdom": "kingdom",
        "phylum": "phylum",
        "class": "class",
        "order": "order",
        "family": "family",
        "genus": "genus",
    }
    for part in lineage.split(";"):
        if ":" not in part:
            continue
        k, v = part.split(":", 1)
        k = k.strip()
        v = v.strip()
        if k in mapping and v:
            out[mapping[k]] = v
    return out


def read_phabox(path: Path):
    with path.open(newline="") as handle:
        return phabox_records(csv.DictReader(handle, delimiter="\t"))


def phabox_records(rows):
    out = {}
    for row in rows:
        votu = row.get("Accession", "")
        if not votu:
            continue
        if votu in out:
            raise ValueError(f"Duplicate PhaBOX Accession: {votu}")
        rec = {
            "phabox_lineage": row.get("Lineage", ""),
            "phabox_genus": row.get("Genus", ""),
            "phabox_genus_cluster": row.get("GenusCluster", ""),
            "phabox_lifestyle": row.get("TYPE", ""),
            "phabox_lifestyle_score": row.get("PhaTYPScore", ""),
            "phabox_host": row.get("Host", ""),
            "phabox_host_score": row.get("CHERRYScore", ""),
            "phabox_host_method": row.get("Method", ""),
            "phabox_host_ncbi_lineage": row.get("Host_NCBI_lineage", ""),
            "phabox_host_gtdb_lineage": row.get("Host_GTDB_lineage", ""),
        }
        for rank, value in parse_phabox_lineage(row.get("Lineage", "")).items():
            rec[f"phabox_{rank}"] = value or "Unclassified"
        out[votu] = rec
    return out
