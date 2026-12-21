"""Source-preserving lifestyle tables from one abundance product."""

import json
import shlex

from control.config import ConfigError
from control.product_bindings import select_product
from lib.contracts import inside, read_json

if CTX.enabled("lifestyle_summary"):
    _lifestyle_settings = CTX.module("lifestyle_summary")
    _lifestyle_annotation = _lifestyle_settings["annotation"]
    _lifestyle_abundance = _lifestyle_settings["abundance"]
    _lifestyle_legacy_status = _lifestyle_settings["source_status"]
    _lifestyle_choices = [
        _lifestyle_settings[name] for name in ("catalog_product", "feature_product", "abundance_product")
    ]
    if _lifestyle_annotation or _lifestyle_abundance:
        if not (_lifestyle_annotation and _lifestyle_abundance) or any(_lifestyle_choices):
            raise ValueError("lifestyle_summary needs both legacy tables without a typed product selection")
        _lifestyle_legacy = {
            "annotation": CTX.data_path(_lifestyle_annotation),
            "abundance": CTX.data_path(_lifestyle_abundance),
        }
        if _lifestyle_legacy_status:
            _lifestyle_legacy["source-status"] = CTX.data_path(_lifestyle_legacy_status)
        _lifestyle_input_files = list(_lifestyle_legacy.values())
        _lifestyle_arguments = shlex.join(
            [arg for key, path in _lifestyle_legacy.items() for arg in (f"--{key}", path)]
        )
    else:
        if _lifestyle_legacy_status:
            raise ValueError("lifestyle_summary.source_status requires the legacy tables")
        # Without a catalog product (a catalog given as inputs.viral_catalog) the FASTA is the axis.
        _lifestyle_catalog = (
            CTX.product("votu_catalog@1", name=_lifestyle_settings["catalog_product"])
            if _lifestyle_settings["catalog_product"] or CTX.products("votu_catalog@1")
            else None
        )
        _lifestyle_set = CTX.product("abundance_set@1", name=_lifestyle_settings["abundance_product"])
        _lifestyle_selected = _lifestyle_settings["feature_product"]
        _lifestyle_candidates = [
            item
            for item in CTX.products("votu_features@1")
            if any(
                item_field.get("compatibility_name") == "phabox_lifestyle" and item_field["type"] == "string"
                for item_field in item.fields.values()
            )
        ]
        if not _lifestyle_candidates:
            raise ConfigError(
                "lifestyle_summary needs a votu_features@1 product with a lifestyle field",
                code="CFG015",
            )
        if _lifestyle_selected is None:
            _lifestyle_selected = select_product(_lifestyle_candidates, "votu_features@1").name
        _lifestyle_features = CTX.product("votu_features@1", name=_lifestyle_selected)
        if _lifestyle_features not in _lifestyle_candidates:
            raise ValueError("Selected feature must declare one string compatibility field phabox_lifestyle")
        _lifestyle_input_files = list(_lifestyle_features.files.values())
        if _lifestyle_catalog is None:
            _lifestyle_catalog_file = CTX.catalog()
            _lifestyle_input_files.append(_lifestyle_catalog_file)
        else:
            _lifestyle_catalog_file = _lifestyle_catalog.files["manifest"]
        for _lifestyle_bundle in (item for item in (_lifestyle_catalog, _lifestyle_set) if item):
            if "manifest" not in _lifestyle_bundle.files:
                raise ValueError(f"{_lifestyle_bundle.name} needs a file manifest for lifestyle_summary")
            _lifestyle_input_files.extend(_lifestyle_bundle.files.values())
            _lifestyle_manifest = Path(_lifestyle_bundle.files["manifest"])
            if _lifestyle_bundle.origin == "imported" and _lifestyle_manifest.is_file():
                _lifestyle_document = read_json(_lifestyle_manifest)
                if not isinstance(_lifestyle_document, dict) or not isinstance(
                    _lifestyle_document.get("files"), dict
                ):
                    raise ValueError(f"{_lifestyle_manifest}: bundle needs declared file roles")
                for _lifestyle_role, _lifestyle_path in _lifestyle_document["files"].items():
                    _lifestyle_member = str(inside(_lifestyle_manifest.parent, _lifestyle_path))
                    _lifestyle_declared = _lifestyle_bundle.files.get(_lifestyle_role)
                    if _lifestyle_declared and _lifestyle_member != str(Path(_lifestyle_declared).resolve()):
                        raise ValueError(
                            f"{_lifestyle_bundle.name} role {_lifestyle_role} disagrees with its manifest"
                        )
                    _lifestyle_input_files.append(CTX.data_path(_lifestyle_member))
        _lifestyle_input_files = list(dict.fromkeys(_lifestyle_input_files))
        _lifestyle_arguments = shlex.join(
            [
                "--catalog",
                _lifestyle_catalog_file,
                "--abundance-set",
                _lifestyle_set.files["manifest"],
                "--features",
                json.dumps(
                    {
                        _lifestyle_features.name: {
                            "type": _lifestyle_features.kind,
                            **_lifestyle_features.files,
                            "fields": _lifestyle_features.fields,
                        },
                    }
                ),
            ]
        )

    rule summarize_lifestyle_products:
        input:
            _lifestyle_input_files,
        output:
            by_sample=ensure(CTX.result("lifestyle_summary", "lifestyle_by_sample.tsv"), non_empty=True),
            summary=ensure(CTX.result("lifestyle_summary", "lifestyle_summary.tsv"), non_empty=True),
            status=ensure(CTX.result("lifestyle_summary", "status.json"), non_empty=True),
        log:
            CTX.log("lifestyle_summary", "summary.log"),
        benchmark:
            CTX.log("lifestyle_summary", "summary.benchmark.tsv")
        conda:
            CTX.env("core-python")
        params:
            script=str(REPO / "modules/lifestyle_summary/scripts/run.py"),
            out=CTX.result("lifestyle_summary"),
            arguments=_lifestyle_arguments,
        shell:
            "python {params.script:q} {params.arguments} --outdir {params.out:q} > {log:q} 2>&1"

    CTX.targets.extend(list(rules.summarize_lifestyle_products.output))
