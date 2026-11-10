#!/usr/bin/env python3
"""Normalize supplied PHROGs metadata without running a similarity search."""

import argparse
from pathlib import Path


def normalize(source, table, manifest, hhm_dir=None):
    path = Path(source)
    if not path.is_file():
        raise ValueError(f"PHROGs annotation table missing: {path}")
    if hhm_dir and not Path(hhm_dir).is_dir():
        raise ValueError("PHROGs HHM directory is missing")
    out = Path(table)
    out.parent.mkdir(parents=True, exist_ok=True)
    with path.open(encoding="utf-8", errors="replace") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        phrog_index = 0
        rows = 0
        with out.open("w", encoding="utf-8") as target:
            target.write("phrog_id\tcategory\tannotations\n")
            for line in handle:
                if not line.strip():
                    continue
                fields = line.rstrip("\n").split("\t")
                if len(fields) <= phrog_index:
                    continue
                phrog = fields[phrog_index]
                category = fields[1] if len(fields) > 1 else ""
                annotations = " ".join(field for field in fields[2:] if field and field != "-")
                target.write(f"{phrog}\t{category}\t{annotations}\n")
                rows += 1
    if not rows:
        raise ValueError(f"PHROGs annotation table has no data rows: {path}")
    count = len(list(Path(hhm_dir).glob("*.hhm"))) if hhm_dir else 0
    Path(manifest).parent.mkdir(parents=True, exist_ok=True)
    Path(manifest).write_text(
        'field\tvalue\n'
        f'annotation_table\t{path}\nannotation_columns\t{",".join(header)}\nannotation_rows\t{rows}\n'
        f'hhm_dir\t{hhm_dir or ""}\nhhm_profile_count\t{count}\n'
        'hhm_format\tHH-suite .hhm (NOT HMMER3 .hmm)\n'
        'similarity_search\tNOT_WIRED (requires hhsearch/hhblits)\n',
        encoding="utf-8",
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("source", "table", "manifest"):
        parser.add_argument("--" + name, required=True)
    parser.add_argument("--hhm-dir", default="")
    a = parser.parse_args()
    normalize(a.source, a.table, a.manifest, a.hhm_dir)


if __name__ == "__main__":
    main()
