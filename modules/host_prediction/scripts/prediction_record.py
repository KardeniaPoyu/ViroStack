"""Read the already recorded genus table and validate its recorded file identity."""

import hashlib
import json
from pathlib import Path

from lib.states import COMPLETED, EMPTY_CANDIDATES
from source_functions import read_iphop


def iphop_from_record(path):
    record = json.loads(Path(path).read_text())
    state = record.get("status")
    if state == "no_viral_sequences":
        return {}, EMPTY_CANDIDATES
    if state != "completed":
        raise ValueError("iPHoP prediction record is not completed")
    matches = [
        row for row in record.get("files", []) if Path(row["path"]).name == "Host_prediction_to_genus_m90.tsv"
    ]
    if len(matches) != 1:
        raise ValueError("iPHoP genus prediction must have exactly one recorded file")
    item = matches[0]
    file = Path(item["path"]).resolve()
    root = Path(path).resolve().parent
    if not file.is_relative_to(root) or not file.is_file():
        raise ValueError("Missing or unsafe iPHoP output")
    digest = hashlib.sha256(file.read_bytes()).hexdigest()
    if digest != item.get("sha256"):
        raise ValueError("iPHoP genus prediction checksum changed")
    return read_iphop(file), COMPLETED
