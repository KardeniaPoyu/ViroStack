# Results and evidence

Each run separates formal `results/`, intermediate `work/`, `logs/`, `provenance/` and the lightweight `report/`. Module result descriptions are under [modules](../modules/README.md). Keep sequence provenance, candidate/member/representative maps and meaningful filter audits with the relevant products.

| State | Meaning |
|---|---|
| disabled | The module was not requested |
| unavailable | Required inputs or supported assets are absent |
| empty_candidates | Upstream analysis completed but produced no candidates |
| filtered_all | Candidates existed and every candidate was excluded by declared criteria |
| no_hits | A completed search found no accepted hits |
| failed | Execution or content validation failed |
| completed | The requested computational products passed their declared checks |

Missing identifiers or unexecuted annotations must not silently become numerical zero. A genuine zero in a sparse measurement has different meaning from a failed join or absent annotation.

Classification, host prediction, lifestyle and gene-function fields retain evidence sources. Predicted hosts do not prove infection. AMG context does not establish expression. Read abundance is not absolute particle count or activity. Multi-tool disagreement is preserved or resolved by an explicitly documented method, not hidden voting.

Results depend on the selected tools, filters and reference catalog. Comparing different configurations requires acknowledging changes to candidate sets, representative selection and denominators. Existing sequence IDs are not renamed merely to make software naming generic.

The offline preview reads compact summaries, shows stage/module status and links to relevant products and logs. It is not a publication statistics module. A missing preview can be regenerated without repeating scientific computation when its input identities remain valid.

Viral abundance stores per-sample sorted BAMs and indexes with idxstats, coverage and flagstat under `results/viral_abundance/mapping/`, plus primary/strict tables and `mapping_policy_sensitivity.tsv`. Gene-sharing summaries are under `results/gene_sharing/summary/`; the native vConTACT3 output remains under `work/gene_sharing/native/` with acceptance evidence. Preserve both native and derived outputs when interpreting or transferring a run. These files indicate computational products, not scientific acceptance.
