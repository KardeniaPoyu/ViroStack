"""Read the existing annotation tables for the legacy summary view."""

from pathlib import Path

from lib.states import EMPTY_CANDIDATES
from modules.viral_annotation.scripts import native_tables


def genomad(read):
    read.load_table("genomad", native_tables.read_genomad)


def dramv(read):
    if "dramv" in read.bundles:
        from adapters_quant import read_dramv_table

        read.loaded["dramv"] = read_dramv_table(Path(read.inputs["dramv"]), read.expected)
    else:
        read.load_table("dramv", native_tables.read_dramv)


def eggnog(read):
    if read.states["eggnog"] != EMPTY_CANDIDATES:
        read.loaded["eggnog"] = native_tables.read_eggnog(
            Path(read.inputs["eggnog"]), {name: name for name in read.expected}
        )


def imgvr(read):
    if "imgvr" in read.bundles:
        from adapters_host import read_imgvr_bundle

        read.loaded["imgvr"], read.metadata = read_imgvr_bundle(
            read.inputs["imgvr"],
            read.inputs["imgvr_metadata"],
            expected=read.lengths,
            identity_percent=read.identity,
            query_coverage_percent=read.coverage,
            state=read.states["imgvr"],
        )
    elif "imgvr" in read.inputs and read.states["imgvr"] != EMPTY_CANDIDATES:
        read.loaded["imgvr"] = native_tables.best_imgvr_hits(
            Path(read.inputs["imgvr"]),
            identity_percent=read.identity,
            query_coverage_percent=read.coverage,
        )


def imgvr_metadata(read):
    if "imgvr_metadata" in read.inputs and "imgvr" not in read.bundles:
        read.metadata = native_tables.imgvr_metadata(
            Path(read.inputs["imgvr_metadata"]),
            {row["imgvr_uvig"] for row in read.loaded.get("imgvr", {}).values()},
        )
    view = read.views.setdefault("imgvr_metadata", {})
    for votu, row in read.loaded.get("imgvr", {}).items():
        record = read.metadata.get(row["imgvr_uvig"], {})
        view[votu] = {
            "imgvr_lineage": record.get("Taxonomic classification", ""),
            "imgvr_host": record.get("Host taxonomy prediction", ""),
            "imgvr_host_method": record.get("Host prediction method", ""),
        }
