"""The FASTA reader every workflow script uses for a user's FASTA; sequences are never rewritten.

A file that starts with the gzip signature is read through gzip, whatever its name, so a catalog
that `init --catalog` accepted as `.fna.gz` reads exactly like its plain `.fna` (audit V37).
`catalogs/common.py` builds its stricter reader on the same records. A script that hands the file to
a tool hands it `tool_input` or `copy_fasta`: plain text, the same bytes for either form.
"""

from __future__ import annotations

import gzip
import shutil
from pathlib import Path
from typing import IO, Iterator

GZIP_SIGNATURE = b"\x1f\x8b"


def is_gzip(path: Path | str) -> bool:
    """Whether the file starts with the gzip signature (the name is not consulted)."""
    with Path(path).open("rb") as probe:
        return probe.read(len(GZIP_SIGNATURE)) == GZIP_SIGNATURE


def open_fasta(path: Path | str) -> IO[str]:
    """Text handle on a plain or gzip-compressed FASTA."""
    if is_gzip(path):
        return gzip.open(path, "rt", encoding="utf-8")
    return Path(path).open(encoding="utf-8")


def copy_fasta(source: Path | str, destination: Path | str) -> Path:
    """Copy a FASTA for a tool that reads plain text: a plain file byte for byte, gzip decompressed."""
    destination = Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    opener = gzip.open if is_gzip(source) else open
    with opener(source, "rb") as reader, destination.open("wb") as writer:
        shutil.copyfileobj(reader, writer)
    return destination


def tool_input(path: Path | str, staged: Path | str) -> Path | str:
    """The FASTA a tool is given: ``path`` itself when plain, else its plain copy written to ``staged``."""
    return copy_fasta(path, staged) if is_gzip(path) else path


def fasta_records(path: Path | str) -> Iterator[tuple[str, str, str]]:
    """Yield ``(identifier, description, sequence)`` in file order.

    The description is the header after ``>``; the identifier is its first word. Blank lines are
    skipped and sequence lines joined as they are (case kept).
    """
    identifier = description = None
    parts: list[str] = []
    with open_fasta(path) as handle:
        for line in handle:
            line = line.strip()
            if line.startswith(">"):
                if identifier is not None:
                    yield identifier, description, "".join(parts)
                description = line[1:].strip()
                if not description:
                    raise ValueError(f"{path}: FASTA record without an identifier")
                identifier, parts = description.split()[0], []
            elif line:
                if identifier is None:
                    raise ValueError(f"{path}: sequence data before the first header")
                parts.append(line)
    if identifier is not None:
        yield identifier, description, "".join(parts)


def read_fasta(path: Path | str) -> Iterator[tuple[str, str]]:
    """Yield ``(identifier, sequence)``; the identifier is the header up to the first whitespace."""
    for identifier, _, sequence in fasta_records(path):
        yield identifier, sequence


def sequence_lengths(path: Path | str) -> dict[str, int]:
    """Length per identifier; duplicate identifiers are an error."""
    lengths: dict[str, int] = {}
    for identifier, sequence in read_fasta(path):
        if identifier in lengths:
            raise ValueError(f"{path}: duplicate FASTA identifier {identifier}")
        lengths[identifier] = len(sequence)
    return lengths


def n50(lengths: list[int]) -> int | None:
    """Length of the contig at which the descending cumulative sum first reaches half the total."""
    total = sum(lengths)
    if not total:
        return None
    running = 0
    for length in sorted(lengths, reverse=True):
        running += length
        if 2 * running >= total:
            return length
    raise AssertionError("unreachable")
