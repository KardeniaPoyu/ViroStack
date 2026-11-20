# PhaBOX

Enable the module and set its table path to a previously generated PhaBOX table. Select the catalog that the saved records belong to. A saved source status can preserve the original observed state. The output is a catalog-bound feature table with its existing typed receipt.

Set `source: native` to use the module's registered PhaBOX environment and configured database with the selected catalog. Leave `table` and `source_status` unset in this mode. Existing recipes still select PhaBOX through `viral_annotation.parameters.tools.phabox`.
