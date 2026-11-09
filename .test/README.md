# Test scope

The automated structural suite lives in `tests/`. CI builds and plans the synthetic QC example in an external temporary project. It does not fetch databases, create scientific tool environments, execute fastp or validate biological results. See [validation](../docs/development/validation.md).

The catalog's automatic rulegraph command is not configured as a standalone in-tree test case: this workflow requires an explicit external project configuration. Catalog metadata does not authorize publication.
