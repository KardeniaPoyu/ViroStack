"""Intake check for paired FASTQ input: gzip integrity, equal record counts, read-name pairing, md5.

Each file is streamed once; its facts are cached under PROJECT/.workflow/intake by path, size,
mtime and inode (control.statcache), so a large file is not read again until it changes.
"""

from __future__ import annotations

import hashlib
import re
import zlib
from pathlib import Path

from control.config import ConfigError
from control.statcache import StatCache

INTAKE_DIR = ".workflow/intake"
SAMPLED_NAMES = 1000
CHUNK = 4 * 1024 * 1024
MD5_COLUMNS = {"read1": "read1_md5", "read2": "read2_md5"}
READ_NUMBER = re.compile(rb"^([12]):")
MATE_SUFFIX = re.compile(rb"/[12]$")


def parse_header(line: bytes) -> tuple[str, str]:
    """(pairing key, mate number from the Illumina comment or '') of a FASTQ header line."""
    fields = line.strip().lstrip(b"@").split(None, 1)
    key = MATE_SUFFIX.sub(b"", fields[0] if fields else b"")
    comment = READ_NUMBER.match(fields[1]) if len(fields) > 1 else None
    return key.decode("ascii", "replace"), comment.group(1).decode() if comment else ""


class Decoder:
    """Streams (possibly multi-member) gzip or plain bytes and reports the first defect."""

    def __init__(self, gzipped: bool) -> None:
        self.gzipped = gzipped
        self.current = zlib.decompressobj(31) if gzipped else None
        self.complete = True

    def feed(self, data: bytes) -> bytes:
        if not self.gzipped:
            return data
        out = []
        while data:
            out.append(self.current.decompress(data))
            self.complete = self.current.eof
            data = self.current.unused_data
            if self.current.eof and data:
                self.current = zlib.decompressobj(31)
        return b"".join(out)


def scan_fastq(sample: str, path: Path, want_md5: bool) -> dict:
    """Facts about one FASTQ file; raises ConfigError (INT001) for a corrupt or truncated file."""
    decoder = Decoder(str(path).endswith(".gz"))
    md5 = hashlib.md5() if want_md5 else None
    lines = 0
    last = b"\n"
    head = bytearray()
    tail = b""
    total = 0
    try:
        with path.open("rb") as handle:
            for raw in iter(lambda: handle.read(CHUNK), b""):
                if md5 is not None:
                    md5.update(raw)
                data = decoder.feed(raw)
                if not data:
                    continue
                lines += data.count(b"\n")
                last = data[-1:]
                total += len(data)
                if head.count(b"\n") < 4 * SAMPLED_NAMES:
                    head += data
                tail = (tail + data)[-CHUNK:]
    except (zlib.error, OSError, EOFError) as exc:
        raise ConfigError(
            f"sample {sample}: {path} is not a readable gzip file ({exc}); "
            f"decoded about {lines // 4} complete records before the failure",
            code="INT001",
        ) from exc
    if decoder.gzipped and not decoder.complete:
        raise ConfigError(
            f"sample {sample}: {path} is truncated (gzip stream ends early after about {lines // 4} records)",
            code="INT001",
        )
    lines += 0 if last == b"\n" else 1
    if total == 0 or lines % 4:
        raise ConfigError(
            f"sample {sample}: {path} is empty or ends in the middle of a record "
            f"({lines} lines; FASTQ needs a multiple of 4), after record {lines // 4}",
            code="INT001",
        )
    return summarize(sample, path, head, tail, total, lines, md5)


def summarize(sample: str, path: Path, head: bytearray, tail: bytes, total: int, lines: int, md5) -> dict:
    head_lines = bytes(head).split(b"\n")[: 4 * SAMPLED_NAMES]
    if not head_lines[0].startswith(b"@"):
        message = f"sample {sample}: {path} does not start with a FASTQ header (record 1)"
        raise ConfigError(message, code="INT001")
    head_names = [parse_header(line)[0] for line in head_lines[0::4] if line]
    mate = parse_header(head_lines[0])[1]
    tail_lines = tail.split(b"\n")
    if tail_lines and tail_lines[-1] == b"":
        tail_lines.pop()
    if total > len(tail):
        tail_lines = tail_lines[1:]
    first_line = lines - len(tail_lines)
    numbered = enumerate(tail_lines, first_line)
    tail_names = [parse_header(line)[0] for number, line in numbered if number % 4 == 0]
    return {
        "records": lines // 4,
        "head": head_names,
        "tail": tail_names[-SAMPLED_NAMES:],
        "mate": mate,
        "md5": md5.hexdigest() if md5 is not None else None,
    }


def file_facts(sample: str, path: Path, want_md5: bool, cache: StatCache) -> dict:
    stored = cache.get(path)
    if stored and (not want_md5 or stored.get("md5")):
        return stored
    facts = scan_fastq(sample, path, want_md5)
    cache.put(path, facts)
    return facts


def pair_problems(sample: str, first: tuple[Path, dict], second: tuple[Path, dict]) -> list[ConfigError]:
    (path1, facts1), (path2, facts2) = first, second
    if facts1["records"] != facts2["records"]:
        message = (
            f"sample {sample}: read1 has {facts1['records']} records but read2 has {facts2['records']} "
            f"({path1} vs {path2}); lost or truncated reads"
        )
        return [ConfigError(message, code="INT002")]
    if facts1["mate"] == "2" and facts2["mate"] == "1":
        message = (
            f"sample {sample}: read1 carries mate 2 and read2 mate 1; "
            f"the files look swapped ({path1}, {path2})"
        )
        return [ConfigError(message, code="INT003")]
    for index, (name1, name2) in enumerate(zip(facts1["head"], facts2["head"]), start=1):
        if name1 != name2:
            return [mismatch(sample, path1, path2, index, name1, name2)]
    count = min(len(facts1["tail"]), len(facts2["tail"]))
    start = facts1["records"] - count + 1
    pairs = zip(facts1["tail"][-count:], facts2["tail"][-count:]) if count else []
    for index, (name1, name2) in enumerate(pairs, start=start):
        if name1 != name2:
            return [mismatch(sample, path1, path2, index, name1, name2)]
    return []


def mismatch(sample: str, path1: Path, path2: Path, index: int, name1: str, name2: str) -> ConfigError:
    message = (
        f"sample {sample}: read names differ at record {index}: {name1!r} in {path1} "
        f"but {name2!r} in {path2}"
    )
    return ConfigError(message, code="INT003")


def md5_problem(sample: str, path: Path, expected: str, observed: str) -> ConfigError:
    message = f"sample {sample}: md5 of {path} is {observed}, the samples table lists {expected}"
    return ConfigError(message, code="INT004")


def check_sample(sample: str, row: dict, cache: StatCache) -> list[ConfigError]:
    paths = {key: Path(row[key]) for key in ("read1", "read2")}
    expected = {key: row.get(column, "").strip().lower() for key, column in MD5_COLUMNS.items()}
    problems: list[ConfigError] = []
    facts = {}
    for key, path in paths.items():
        try:
            facts[key] = file_facts(sample, path, bool(expected[key]), cache)
        except ConfigError as exc:
            problems.append(exc)
            continue
        if expected[key] and facts[key]["md5"] != expected[key]:
            problems.append(md5_problem(sample, path, expected[key], facts[key]["md5"]))
    if len(facts) == 2:
        problems += pair_problems(sample, (paths["read1"], facts["read1"]), (paths["read2"], facts["read2"]))
    return problems


def intake_errors(ctx) -> list[ConfigError]:
    """Problems in the paired reads the enabled modules consume; existing files only."""
    cache = StatCache(Path(ctx.project) / INTAKE_DIR)
    used = {Path(item) for item in ctx.input_paths}
    problems: list[ConfigError] = []
    for sample, row in ctx.sample_rows.items():
        paths = [Path(row[key]) for key in ("read1", "read2") if row.get(key)]
        if len(paths) == 2 and all(path in used and path.is_file() for path in paths):
            problems += check_sample(sample, row, cache)
    return problems
