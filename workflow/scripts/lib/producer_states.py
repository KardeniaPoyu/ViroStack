"""Project module-owned producer words into the public state vocabulary."""

from __future__ import annotations

from pathlib import Path

from lib.contracts import read_json
from lib.states import LEGACY, PUBLIC, public_state

REPO = Path(__file__).resolve().parents[3]
DECLARATION = "producer-states.json"


def _declared_words(repo: Path) -> dict[str, str]:
    words, positions = {}, set()
    for file in sorted((repo / "modules").glob(f"*/{DECLARATION}")):
        if not file.resolve().is_relative_to(repo):
            raise ValueError(f"{file}: producer state declaration leaves its checkout")
        document = read_json(file)
        if (
            not isinstance(document, dict)
            or set(document) != {"schema_version", "words"}
            or type(document["schema_version"]) is not int
            or document["schema_version"] != 1
            or not isinstance(document["words"], dict)
            or not document["words"]
        ):
            raise ValueError(f"{file}: expected version 1 producer state words")
        for word, entry in document["words"].items():
            if (
                not word.isidentifier()
                or word in PUBLIC
                or word in LEGACY
                or word in words
                or not isinstance(entry, dict)
                or set(entry) != {"state", "order"}
                or not isinstance(entry["state"], str)
                or entry["state"] not in PUBLIC
                or type(entry["order"]) is not int
                or entry["order"] < 1
                or entry["order"] in positions
            ):
                raise ValueError(f"{file}: invalid or conflicting producer state word {word!r}")
            words[word] = (entry["order"], entry["state"])
            positions.add(entry["order"])
    return {word: state for word, (_, state) in sorted(words.items(), key=lambda item: item[1][0])}


def load_producer_words(repo: Path | str = REPO) -> dict[str, str]:
    """Read the installed declarations, including when an older checkout has none."""
    repo = Path(repo).resolve()
    found = _declared_words(repo)
    return _declared_words(REPO) if not found and repo != REPO else found


PRODUCER_WORDS = load_producer_words()


def producer_state(word: str) -> str:
    """Translate a producer-specific, public or historical state word."""
    return public_state(PRODUCER_WORDS.get(word, word))


def producer_record(word: str, **details: object) -> dict:
    """Record the public state and the original producer vocabulary word."""
    return {
        "schema_version": 1,
        "state": producer_state(word),
        "status": word,
        **details,
    }
