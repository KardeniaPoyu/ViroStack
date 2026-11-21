"""Read the existing host report evidence for the retained view."""

from pathlib import Path

from lib.states import EMPTY_CANDIDATES
from modules.host_prediction.scripts.prediction_record import iphop_from_record
from modules.host_prediction.scripts.saved_iphop_table import read_iphop


def iphop(read):
    if "iphop" in read.bundles:
        from adapters_host import read_iphop_tsv

        rows = read_iphop_tsv(Path(read.inputs["iphop"]))
        if read.states["iphop"] == EMPTY_CANDIDATES and rows:
            raise ValueError("iPHoP reports empty_candidates with genus rows")
        read.loaded["iphop"] = rows
    else:
        read.load_table("iphop", read_iphop)


def host_record(read):
    if "iphop" in read.bundles:
        from adapters_host import read_iphop_record

        rows, state = read_iphop_record(
            read.inputs["iphop_record"], read.catalog, native_dir=read.inputs.get("iphop_native")
        )
    else:
        rows, state = iphop_from_record(read.inputs["iphop_record"])
    read.loaded["iphop"], read.states["iphop"] = rows, state
    read.origins["iphop"] = "this_run"
