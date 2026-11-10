# Test scope

The automated suite lives in `tests/`. CI also builds and plans the synthetic QC example in an external temporary project, without databases or tool environments. Verification levels: [evidence](../docs/development/evidence.md).

The catalog's automatic rulegraph command is not an in-tree test case, because the workflow needs an explicit external project configuration.
